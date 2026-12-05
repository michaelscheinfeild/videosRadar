"""Coherent pulsed MTI simulation and figure generation."""

from dataclasses import dataclass
from pathlib import Path
import argparse

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter


ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "figuresGenereted"


@dataclass(frozen=True)
class Radar:
    c: float = 299_792_458.0
    carrier: float = 10e9
    prf: float = 5000.0
    pulses: int = 256
    pulse_width: float = 2e-6
    fs: float = 20e6
    max_range: float = 15_000.0
    noise: float = 0.015
    seed: int = 42

    @property
    def wavelength(self):
        return self.c / self.carrier

    @property
    def pri(self):
        return 1 / self.prf


@dataclass(frozen=True)
class Target:
    name: str
    range_m: float
    velocity: float
    amplitude: float
    phase: float


TARGETS = (
    Target("Building 1", 3000, 0, 1.0, 0.2),
    Target("Building 2", 6000, 0, 0.9, -0.5),
    Target("Aircraft 1", 4000, -30, 0.65, 0.8),
    Target("Aircraft 2", 8000, -12, 0.65, -1.0),
    Target("Aircraft 3", 10000, 20, 0.65, 1.5),
)


def doppler(target, radar):
    return -2 * target.velocity / radar.wavelength


def simulate(radar=Radar(), targets=TARGETS):
    """Return fast-time/range axes and complex pulse-by-range receiver matrix.

    Linear interpolation of a sampled rectangular pulse models fractional
    delays; phase is coherent from pulse to pulse. Noise is complex RMS noise.
    """
    if radar.pulses < 3 or radar.fs <= 0 or radar.prf <= 0 or radar.pulse_width <= 0:
        raise ValueError("At least three pulses and positive sampling parameters are required.")
    if radar.max_range <= 0 or radar.noise < 0:
        raise ValueError("Range must be positive and noise must be nonnegative.")
    if 2 * radar.max_range / radar.c + radar.pulse_width > radar.pri:
        raise ValueError("The simulated range and pulse width must fit inside one PRI.")
    if any(abs(doppler(t, radar)) >= radar.prf / 2 for t in targets):
        raise ValueError("A target Doppler is outside the unambiguous interval.")
    if any(t.range_m < 0 or t.range_m + t.velocity * (radar.pulses - 1) * radar.pri < 0
           or max(t.range_m, t.range_m + t.velocity * (radar.pulses - 1) * radar.pri)
           + radar.c * radar.pulse_width / 2 > radar.max_range for t in targets):
        raise ValueError("Target echoes must stay inside the simulated range window.")

    count = int(np.ceil(2 * radar.max_range * radar.fs / radar.c)) + 1
    fast = np.arange(count) / radar.fs
    ranges = fast * radar.c / 2
    slow = np.arange(radar.pulses) * radar.pri
    # One sample of padding on either side makes the interpolation zero outside.
    pulse_samples = int(round(radar.pulse_width * radar.fs))
    if pulse_samples < 1:
        raise ValueError("Pulse width must span at least one fast-time sample.")
    pulse_axis = np.arange(-1, pulse_samples + 1)
    pulse = np.r_[0.0, np.ones(pulse_samples), 0.0]
    x = np.zeros((radar.pulses, count), dtype=np.complex128)
    for target in targets:
        delays = 2 * (target.range_m + target.velocity * slow) / radar.c
        phase = target.phase + 2 * np.pi * doppler(target, radar) * slow
        for m, delay in enumerate(delays):
            envelope = np.interp((fast - delay) * radar.fs, pulse_axis, pulse, left=0, right=0)
            x[m] += target.amplitude * envelope * np.exp(1j * phase[m])
    rng = np.random.default_rng(radar.seed)
    if radar.noise:
        x += radar.noise / np.sqrt(2) * (rng.standard_normal(x.shape) + 1j * rng.standard_normal(x.shape))
    return fast, ranges, slow, x


def gates(radar, targets=TARGETS):
    """Sample the middle of each uncompressed echo, not its leading edge."""
    return [int(round((2 * t.range_m / radar.c + radar.pulse_width / 2) * radar.fs)) for t in targets]


def cancel(x):
    """A one-PRI delay and subtraction; omit the unavailable first output."""
    return x[1:] - x[:-1]


def spectrum(x, radar, nfft=1024):
    """Hann-windowed slow-time FFT, amplitude normalized by window sum."""
    window = np.hanning(x.shape[0])
    if x.ndim == 2:
        window = window[:, None]
    fft = np.fft.fftshift(np.fft.fft(x * window, n=nfft, axis=0), axes=0)
    return np.fft.fftshift(np.fft.fftfreq(nfft, radar.pri)), fft / np.sum(np.hanning(x.shape[0]))


def db(value, reference=1):
    return 20 * np.log10(np.maximum(np.abs(value) / reference, 1e-8))


def finish(fig, filename, formula):
    OUTPUT.mkdir(parents=True, exist_ok=True)
    fig.text(0.5, 0.01, formula, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.045, 1, 0.95))
    fig.savefig(OUTPUT / filename, dpi=140)
    plt.close(fig)
    return OUTPUT / filename


def figure_tx(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, ax = plt.subplots(2, 2, figsize=(12, 7))
    t = np.arange(int(4 * radar.pulse_width * radar.fs)) / radar.fs
    p = (t < radar.pulse_width).astype(float)
    for a, val, title in zip(ax.flat[:3], (p, p, p * 0), ("Envelope", "In-phase I", "Quadrature Q")):
        a.plot(t * 1e6, val)
        a.set(title=title, xlabel="Fast time (µs)", ylabel="Amplitude", ylim=(-0.15, 1.2))
        a.grid(alpha=.3)
    t = np.arange(int(4 * radar.pri * radar.fs)) / radar.fs
    ax[1, 1].plot(t * 1e3, (np.remainder(t, radar.pri) < radar.pulse_width).astype(float))
    ax[1, 1].set(title="Pulse train: four PRIs", xlabel="Time (ms)", ylabel="Amplitude", ylim=(-.15, 1.2))
    fig.suptitle("01 — Transmit: complex baseband, not a sampled 10 GHz carrier")
    return finish(fig, "01_transmitted_pulse.png", r"$p(t)=1$ for $0\leq t<T_p$, otherwise $0$;  $T=1/\mathrm{PRF}$")


def figure_echo(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, axes = plt.subplots(3, 1, figsize=(13, 9))
    axes[0].plot(fast * 1e6, abs(x[0]))
    axes[0].set(xlabel="Fast time (µs)", ylabel="|echo|", title="Received echo envelope")
    axes[1].plot(ranges / 1000, abs(x[0]))
    axes[1].set(xlabel="Range of leading edge (km)", ylabel="|echo|", title="Range = c × fast time / 2")
    axes[2].plot(fast * 1e6, abs(x[0]), label="received")
    axes[2].plot(fast * 1e6, (fast < radar.pulse_width).astype(float), label="transmitted")
    axes[2].set(xlabel="Time since transmit (µs)", ylabel="Envelope", title="Transmit and delayed echoes")
    axes[2].legend()
    for a in axes[:2]:
        for target in targets:
            pos = 2 * target.range_m / radar.c * 1e6 if a is axes[0] else target.range_m / 1000
            a.axvline(pos, color="black", lw=.6, ls=":")
            a.text(pos, .98, target.name, transform=a.get_xaxis_transform(),
                   rotation=90, va="top", fontsize=8,
                   bbox={"facecolor": "white", "edgecolor": "none", "alpha": .7})
    fig.suptitle("02 — Propagation and received echoes")
    return finish(fig, "02_received_echoes.png", r"$\tau_i=2R_i/c$;  $x[m,n]=\sum_i A_i p(nT_s-\tau_i[m])e^{j\phi_i[m]}+w[m,n]$")


def figure_cube(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, ax = plt.subplots(figsize=(12, 5))
    im = ax.imshow(abs(x), origin="lower", aspect="auto", extent=(0, ranges[-1] / 1000, 0, radar.pulses - 1), cmap="viridis")
    for t in targets:
        ax.axvline(t.range_m / 1000, color="white", lw=.6, ls=":")
        ax.text(t.range_m / 1000, radar.pulses - 1, t.name, rotation=90, color="white", va="top", fontsize=8)
    ax.set(xlabel="Range (km)", ylabel="Pulse number (slow time)", title="03 — Receiver matrix magnitude |X[m,n]|")
    fig.colorbar(im, ax=ax, label="Magnitude")
    return finish(fig, "03_received_data_cube.png", r"$X\in\mathbb{C}^{N_p\times N_r}$: rows = pulses, columns = fast-time range samples")


def figure_iq(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, axes = plt.subplots(5, 4, figsize=(15, 12), sharex=True)
    for row, (target, gate) in enumerate(zip(targets, gates(radar, targets))):
        z = x[:, gate]
        for col, values in enumerate((z.real, z.imag, abs(z), np.angle(z))):
            axes[row, col].plot(np.arange(len(z)), values, lw=.8)
            axes[row, col].grid(alpha=.25)
        axes[row, 0].set_ylabel(target.name)
    for a, title in zip(axes[0], ("I", "Q", "Magnitude", "Wrapped phase (rad)")):
        a.set_title(title)
    for a in axes[-1]:
        a.set_xlabel("Pulse number")
    fig.suptitle("04 — Coherent phase detector at each fixed range gate")
    return finish(fig, "04_phase_detector_IQ.png", r"$z=I+jQ$;  $|z|=\sqrt{I^2+Q^2}$;  $\phi=\mathrm{atan2}(Q,I)$")


def phase_estimates(radar, slow, x, targets=TARGETS):
    return [np.polyfit(slow, np.unwrap(np.angle(x[:, gate])), 1)[0] / (2 * np.pi)
            for gate in gates(radar, targets)]


def figure_phase(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    for target, gate, ax in zip(targets, gates(radar, targets), axes.flat[1:]):
        phase = np.unwrap(np.angle(x[:, gate]))
        axes.flat[0].plot(slow * 1000, phase, label=target.name)
        ax.plot(slow * 1000, phase)
        ax.set(title=f"{target.name}: {doppler(target, radar):+.1f} Hz", xlabel="Slow time (ms)", ylabel="Phase (rad)")
    axes.flat[0].set(title="All targets", xlabel="Slow time (ms)", ylabel="Unwrapped phase (rad)")
    axes.flat[0].legend(fontsize=8)
    fig.suptitle("05 — Pulse-to-pulse phase progression")
    estimates = phase_estimates(radar, slow, x, targets)
    return finish(fig, "05_phase_progression.png",
                  r"$\phi_u=\mathrm{unwrap}(\angle z)$; $\hat f_d=(d\phi_u/dt)/(2\pi)$" + "\n"
                  + "Estimated / theoretical Hz: " + "; ".join(
                      f"{t.name} {e:+.1f} / {doppler(t, radar):+.1f}" for t, e in zip(targets, estimates)))


def figure_spectra(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, axes = plt.subplots(5, 1, figsize=(12, 11), sharex=True)
    freq, spec = spectrum(x[:, gates(radar, targets)], radar)
    for i, (target, ax) in enumerate(zip(targets, axes)):
        ax.plot(freq, db(spec[:, i]), lw=1)
        ax.axvline(doppler(target, radar), color="red", ls="--", label="theoretical")
        ax.set(ylabel="dB", title=target.name, ylim=(-80, 5))
        ax.legend(loc="upper right")
    axes[-1].set_xlabel("Doppler frequency (Hz)")
    fig.suptitle("06 — Hann-windowed Doppler spectra")
    return finish(fig, "06_doppler_spectra.png", r"$X_D[k,n]=\sum_m w[m]x[m,n]e^{-j2\pi km/N_{\rm FFT}}$; zero padding smooths, not resolves")


def figure_delay(radar, fast, ranges, slow, x, targets=TARGETS):
    fig, axes = plt.subplots(2, 2, figsize=(13, 7))
    for row, index in enumerate((0, 2)):
        target = targets[index]
        gate = gates(radar, targets)[index]
        z = x[:, gate]
        axes[row, 0].plot(slow[1:] * 1000, z[1:].real, label="current I")
        axes[row, 0].plot(slow[1:] * 1000, z[:-1].real, label="previous I", alpha=.7)
        axes[row, 0].set(title=target.name + ": pulse videos", xlabel="Slow time (ms)", ylabel="I")
        axes[row, 0].legend()
        axes[row, 1].plot(z[1:].real, z[1:].imag, ".", ms=2, label="current I/Q")
        axes[row, 1].plot(z[:-1].real, z[:-1].imag, ".", ms=2, label="previous I/Q")
        axes[row, 1].set(title=target.name + ": complex overlay", xlabel="I", ylabel="Q")
        axes[row, 1].legend()
    fig.suptitle("07 — One-PRI delay retains the previous pulse at the same range gate")
    return finish(fig, "07_delay_line.png", r"$x_d[m,n]=x[m-1,n]$; the first pulse has no previous observation")


def figure_mti(radar, fast, ranges, slow, x, targets=TARGETS):
    y = cancel(x)
    fig, axes = plt.subplots(5, 1, figsize=(12, 10), sharex=True)
    for target, gate, ax in zip(targets, gates(radar, targets), axes):
        ax.plot(slow[1:] * 1000, abs(x[1:, gate]), label="before", alpha=.8)
        ax.plot(slow[1:] * 1000, abs(y[:, gate]), label="after", alpha=.8)
        ax.set(ylabel="Magnitude", title=target.name)
        ax.legend(loc="upper right")
    axes[-1].set_xlabel("Slow time (ms)")
    fig.suptitle("08 — Complex subtraction suppresses stationary returns")
    return finish(fig, "08_mti_output.png", r"$y[m,n]=x[m,n]-x[m-1,n]$; subtraction precedes magnitude")


def figure_before_after(radar, fast, ranges, slow, x, targets=TARGETS):
    gs = gates(radar, targets)
    freq, before = spectrum(x[:, gs], radar)
    _, after = spectrum(cancel(x)[:, gs], radar)
    fig, axes = plt.subplots(5, 1, figsize=(12, 11), sharex=True)
    for i, (target, ax) in enumerate(zip(targets, axes)):
        ax.plot(freq, db(before[:, i]), label="before")
        ax.plot(freq, db(after[:, i]), label="after", alpha=.8)
        ax.axvline(doppler(target, radar), color="black", ls=":", lw=.8)
        ax.set(title=target.name, ylabel="dB", ylim=(-90, 8))
        ax.legend()
    axes[-1].set_xlabel("Doppler frequency (Hz)")
    fig.suptitle("09 — Doppler spectra before and after the canceller")
    return finish(fig, "09_doppler_before_after.png", r"$Y_D=\mathrm{FFT}_m\{x[m,n]-x[m-1,n]\}$; both spectra use the same amplitude reference")


def figure_maps(radar, fast, ranges, slow, x, targets=TARGETS):
    # 256 FFT bins preserve actual CPI resolution and limit memory.
    freq, before = spectrum(x, radar, nfft=radar.pulses)
    _, after = spectrum(cancel(x), radar, nfft=radar.pulses)
    reference = np.max(abs(before))
    fig = plt.figure(figsize=(16, 6))
    grid = fig.add_gridspec(1, 3, width_ratios=(1, 1, .035))
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])]
    color_axis = fig.add_subplot(grid[0, 2])
    vmax = max(0.0, float(db(np.max(abs(after)), reference)))
    for ax, data, title in zip(axes, (before, after), ("Before MTI", "After MTI")):
        im = ax.pcolormesh(ranges / 1000, freq, db(data, reference), shading="auto", cmap="turbo", vmin=-70, vmax=vmax, rasterized=True)
        for target in targets:
            ax.plot((target.range_m + radar.c * radar.pulse_width / 4) / 1000, doppler(target, radar), "wx", ms=5)
            ax.annotate(target.name, ((target.range_m + radar.c * radar.pulse_width / 4) / 1000, doppler(target, radar)),
                        xytext=(3, 5), textcoords="offset points", color="white", fontsize=8)
        ax.set(title=title, xlabel="Range (km)", ylabel="Doppler frequency (Hz)")
    fig.colorbar(im, cax=color_axis, label="Magnitude (dB, relative to before-MTI peak)")
    fig.suptitle("10 — Range-Doppler maps: common color scale")
    return finish(fig, "10_range_doppler_maps.png", r"$RD(f,R)=|\mathrm{FFT}_{m}\{X[m,R]\}|$; fixed-gate echoes extend over the pulse length")


def figure_response(radar, fast, ranges, slow, x, targets=TARGETS):
    freq = np.linspace(-2 * radar.prf, 2 * radar.prf, 4001)
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.plot(freq / 1000, 2 * abs(np.sin(np.pi * freq * radar.pri)))
    for k in range(-2, 3):
        ax.axvline(k * radar.prf / 1000, color="red", ls=":", lw=.8)
    ax.axvspan(-radar.prf / 2000, radar.prf / 2000, color="green", alpha=.12, label="unambiguous Doppler interval")
    ax.set(xlabel="Doppler frequency (kHz)", ylabel="Amplitude gain", title="11 — Two-pulse canceller frequency response")
    ax.grid(alpha=.3)
    ax.legend()
    return finish(fig, "11_mti_frequency_response.png", r"$H(z)=1-z^{-1}$; $|H(f)|=2|\sin(\pi fT)|$; blind speeds $|v_k|=|k|\lambda\mathrm{PRF}/2$")


FIGURES = (figure_tx, figure_echo, figure_cube, figure_iq, figure_phase, figure_spectra,
           figure_delay, figure_mti, figure_before_after, figure_maps, figure_response)


def animate_targets(radar, targets=TARGETS, duration=100, frames=80):
    """Illustrate movement over an extended time, not the 51 ms radar CPI."""
    OUTPUT.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.set(xlim=(-.5, 13), ylim=(-2, 2), xlabel="Radial distance from radar (km)", yticks=[],
           title="12 — Schematic target motion (extended time, not radar CPI)")
    ax.plot(0, 0, "k^", ms=10, label="Radar")
    rows = np.linspace(-1.4, 1.4, len(targets))
    artists = []
    for target, row in zip(targets, rows):
        stationary = target.velocity == 0
        point, = ax.plot([], [], "s" if stationary else "o", color="royalblue" if stationary else "forestgreen")
        trail, = ax.plot([], [], color="royalblue" if stationary else "forestgreen", alpha=.45)
        text = ax.text(0, row + .12, target.name, fontsize=9)
        artists.append((point, trail, text))
    clock = ax.text(.02, .94, "", transform=ax.transAxes)
    fig.text(.5, .02, r"$R_i(t)=R_i(0)+v_i t$; stationary buildings have $v_i=0$",
             ha="center", fontsize=9)
    ax.grid(alpha=.2)

    def update(frame):
        elapsed = duration * frame / (frames - 1)
        for target, row, (point, trail, text) in zip(targets, rows, artists):
            start = target.range_m / 1000
            end = (target.range_m + target.velocity * elapsed) / 1000
            point.set_data([end], [row])
            trail.set_data([start, end], [row, row])
            text.set_position((end, row + .12))
        clock.set_text(f"Illustrative elapsed time: {elapsed:.1f} s")
        return [clock] + [item for group in artists for item in group]

    animation = FuncAnimation(fig, update, frames=frames, interval=100, blit=True)
    path = OUTPUT / "12_target_motion.gif"
    animation.save(path, writer=PillowWriter(fps=10))
    plt.close(fig)
    return path


def validation(radar, slow, x, targets=TARGETS):
    """Return numeric metrics without hiding zero-noise infinite suppression."""
    estimates = phase_estimates(radar, slow, x, targets)
    freq, spec = spectrum(x[:, gates(radar, targets)], radar)
    y = cancel(x)
    rows = []
    for i, (target, gate, estimate) in enumerate(zip(targets, gates(radar, targets), estimates)):
        before = np.sqrt(np.mean(abs(x[1:, gate]) ** 2))
        after = np.sqrt(np.mean(abs(y[:, gate]) ** 2))
        suppression = np.inf if after == 0 else 20 * np.log10(before / after)
        rows.append((target.name, doppler(target, radar), estimate, freq[np.argmax(abs(spec[:, i]))], suppression))
    return rows


def write_report(radar, slow, x, targets=TARGETS):
    OUTPUT.mkdir(parents=True, exist_ok=True)
    lines = [
        "# MTI validation",
        "",
        f"PRF = {radar.prf:g} Hz; CPI = {(radar.pulses - 1) * radar.pri * 1000:.1f} ms; "
        f"noise RMS = {radar.noise:g}; seed = {radar.seed}.",
        f"FFT bin spacing before zero padding = {radar.prf / radar.pulses:.2f} Hz; "
        "Hann-window spectral resolution is wider than one bin.",
        "",
        "| Target | Theory (Hz) | Phase slope (Hz) | FFT peak (Hz) | RMS suppression (dB) |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, theoretical, phase, peak, suppression in validation(radar, slow, x, targets):
        lines.append(f"| {name} | {theoretical:.2f} | {phase:.2f} | {peak:.2f} | {suppression:.2f} |")
    lines += ["", "Suppression uses RMS magnitude at the fixed echo-center gate, before and after "
              "subtraction. Noise limits building suppression; moving-target gain can make it negative.", ""]
    path = OUTPUT / "validation.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--noise", type=float, default=Radar.noise, help="Complex RMS noise (default 0.015)")
    parser.add_argument("--seed", type=int, default=Radar.seed)
    args = parser.parse_args()
    radar = Radar(noise=args.noise, seed=args.seed)
    fast, ranges, slow, x = simulate(radar)
    for plot in FIGURES:
        print(plot(radar, fast, ranges, slow, x))
    print(animate_targets(radar))
    print(write_report(radar, slow, x))


if __name__ == "__main__":
    main()
