import unittest

import numpy as np

from mti_simulation import Radar, TARGETS, cancel, doppler, gates, simulate, spectrum, validation


class MTITests(unittest.TestCase):
    def test_noiseless_buildings_cancel_at_every_sample(self):
        radar = Radar(noise=0)
        _, _, _, x = simulate(radar, TARGETS[:2])
        self.assertEqual(np.max(np.abs(cancel(x))), 0)

    def test_doppler_sign_peaks_and_phase_estimates(self):
        radar = Radar(noise=0)
        _, _, slow, x = simulate(radar)
        rows = validation(radar, slow, x)
        self.assertGreater(rows[2][1], 0)
        self.assertGreater(rows[3][1], 0)
        self.assertLess(rows[4][1], 0)
        for _, theoretical, estimate, peak, _ in rows:
            self.assertAlmostEqual(estimate, theoretical, delta=0.01)
            self.assertAlmostEqual(peak, theoretical, delta=radar.prf / 1024 / 2 + 0.01)

    def test_moving_target_filter_gain(self):
        radar = Radar(noise=0)
        _, _, _, x = simulate(radar)
        for target, gate in zip(TARGETS[2:], gates(radar)[2:]):
            actual = np.mean(np.abs(cancel(x)[:, gate])) / np.mean(np.abs(x[1:, gate]))
            expected = 2 * abs(np.sin(np.pi * doppler(target, radar) * radar.pri))
            self.assertAlmostEqual(actual, expected, delta=1e-10)

    def test_noise_is_reproducible_and_clutter_suppressed(self):
        radar = Radar()
        _, _, slow, x = simulate(radar)
        _, _, _, again = simulate(radar)
        np.testing.assert_array_equal(x, again)
        for row in validation(radar, slow, x)[:2]:
            self.assertGreater(row[4], 25)

    def test_delay_is_along_pulses_and_omits_first(self):
        x = np.array([[1 + 1j, 2], [3 + 4j, 5], [7 + 8j, 9]])
        np.testing.assert_array_equal(cancel(x), [[2 + 3j, 3], [4 + 4j, 4]])
        frequency, result = spectrum(x, Radar(), nfft=8)
        self.assertEqual(result.shape, (8, 2))
        self.assertEqual(frequency[4], 0)

    def test_invalid_unambiguous_range_rejected(self):
        with self.assertRaises(ValueError):
            simulate(Radar(max_range=31_000))


if __name__ == "__main__":
    unittest.main()
