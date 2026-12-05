# Coherent pulsed MTI

This simulation follows the coherent MTI block diagram in
[`Figures`](Figures): oscillator/transmitter → antenna and delayed target echoes →
coherent I/Q phase detector → one-PRI delay → complex subtraction → Doppler
analysis. The duplexer and 10 GHz oscillator are represented conceptually, not
sampled or modeled as physical RF components.

## Run

From the repository root, using Python 3.10 or later:

```powershell
python -m pip install -r MTI\requirements.txt
python MTI\mti_simulation.py
```

Or open [`MTI_walkthrough.ipynb`](MTI_walkthrough.ipynb), select an environment
with the same requirements installed, and run all cells. Each cell calls the
same simulation functions as the script; it first generates and then displays
the results. The notebook also displays the existing reference figures. The
notebook may be run from either the repository root or the `MTI` directory.

The script writes 11 PNGs, `12_target_motion.gif`, and `validation.md` into
[`figuresGenereted`](figuresGenereted). Use `--noise 0` for ideal cancellation,
or `--noise 0.03 --seed 10` to change the complex RMS noise and reproducibility.
The motion GIF has a project-specific exception to the repository's global
`*.gif` ignore rule.

Run focused numerical checks:

```powershell
python -m unittest discover -s MTI -p "test_mti.py"
```

## Processing and interpretation

* Each row of `X` is a received pulse, and each column is a fast-time sample.
  Complex I/Q retains phase: `y[m,n] = X[m,n] - X[m-1,n]`. The first output is
  omitted because a previous pulse is unavailable.
* Negative radial velocity is approaching and produces positive Doppler,
  `f_d = -2v/lambda`. The FFT uses a Hann window and its displayed spectrum is
  zero-padded; zero padding does **not** improve physical resolution.
* Each target produces an uncompressed rectangular pulse. Linear interpolation
  of the sampled pulse provides fractional delay; gates are fixed at the
  **center** of each initial echo. Range markers indicate leading-edge range.
  The finite pulse length spreads each echo across about 300 m. The range-axis
  bin spacing is about 7.5 m, not the range resolution.
* The baseline model uses constant amplitudes and per-target initial phases,
  not a radar equation, antenna beam, receiver hardware, or explicit RF
  mixing. Pulse-to-pulse phase uses `2*pi*f_d*m*PRI`; initial phases are
  configurable target properties. Delay changes with range between pulses;
  range and Doppler changes within each pulse are neglected.
* The two range-Doppler maps use the same normalization and color scale so
  clutter cancellation is visible. The MTI filter also changes moving-target
  amplitude according to `2*abs(sin(pi*f_d*PRI))`; it is not a unity-gain
  filter. Noise and the finite observation limit observed suppression.
* The motion GIF deliberately depicts 100 seconds of radial motion to make it
  visible. It is not the 51 ms coherent processing interval (CPI), and it is
  schematic rather than a geographically accurate top-down view.

The optional slider and synchronized dynamic range-Doppler display from the
plan are not included; the reproducible static maps and motion GIF cover the
required stages. See [`PLANmti.md`](PLANmti.md) for the complete original plan.
