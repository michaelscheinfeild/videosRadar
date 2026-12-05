# MTI validation

PRF = 5000 Hz; CPI = 51.0 ms; noise RMS = 0.015; seed = 42.
FFT bin spacing before zero padding = 19.53 Hz; Hann-window spectral resolution is wider than one bin.

| Target | Theory (Hz) | Phase slope (Hz) | FFT peak (Hz) | RMS suppression (dB) |
|---|---:|---:|---:|---:|
| Building 1 | 0.00 | -0.00 | 0.00 | 33.57 |
| Building 2 | 0.00 | 0.00 | 0.00 | 33.26 |
| Aircraft 1 | 2001.38 | 2001.37 | 2001.95 | -5.59 |
| Aircraft 2 | 800.55 | 800.54 | 800.78 | 0.31 |
| Aircraft 3 | -1334.26 | -1334.25 | -1333.01 | -3.45 |

Suppression uses RMS magnitude at the fixed echo-center gate, before and after subtraction. Noise limits building suppression; moving-target gain can make it negative.
