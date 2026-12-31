"""Cross-check the buffered PIMD record monitor against exhaustive frame searches."""
from pathlib import Path
import runpy
import unittest
import numpy as np
from scipy.spatial import cKDTree

Monitor = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'atom_pimd.py'))['SiteMonitor']


def reference(z, box, step, distances, events):
    # Separate scalar reduction, no production record or envelope logic.
    for f, frame in enumerate(z):
        points = frame if box is None else (frame % box) % box
        d, neighbor = cKDTree(points, boxsize=box).query(points, k=2)
        for i, row in enumerate(d):
            if row[1] < distances[i]:
                distances[i] = row[1]
                partner = neighbor[i, int(neighbor[i, 0] == i)]
                events[i] = step, f//3, f%3, partner


def monitor(n, box=None, limit=0.):
    m = Monitor(dict(beads=3, replicas=2, safety=dict(minContactA=limit)), n, box)
    m._update_contact_records = lambda *_: False  # Force the second route.
    return m


class RecordBuffer(unittest.TestCase):
    def test_motion_boundary_crossings_and_exact_extrema(self):
        rng = np.random.default_rng(280)
        for n in (65, 72, 80, 96, 128):
            for box in (None, np.array([7., 8., 9.])):
                d = np.full(n, np.inf)
                events = np.empty((n, 4), int)
                m = monitor(n, box)
                z = rng.uniform(0., 7., (6, n, 3))
                z[0, 0] = -.0001
                origins = []
                for step in range(14):
                    if step:
                        z += rng.normal(0., .0007, z.shape)
                        z[0, 0] = step * .0001
                    if step == 5:
                        z[2, -1] = z[2, 2] + [.04, 0., 0.]
                    if box is not None and step == 9:
                        z[4] += box * [2., -1., 3.]
                    if step == 13:
                        z[1, 7] = z[1, 14]
                    reference(z, box, step, d, events)
                    m.contacts(step, z)
                    np.testing.assert_array_equal(m.distance, d)
                    np.testing.assert_array_equal(m.r_event, events)
                    if step:
                        origins.append(m.contact_buffer[0])
                self.assertIs(origins[0], origins[1])
                self.assertIsNot(origins[0], origins[4])

    def test_first_frame_after_sqrt_rounding_and_neighbor_tie(self):
        z = np.zeros((6, 72, 3))
        z[:, :, 0] = np.arange(72)*4.
        m = monitor(72)
        m.contacts(0, z)
        z[0, 1] = [1., 2.**-26, 0.]
        z[1, 2] = [1., 0., 0.]
        m.contacts(1, z)
        self.assertEqual(m.distance[0], 1.)
        self.assertEqual(m.r_event[0].tolist(), [1, 0, 0, 1])
        z[3, 1:3, 0] = [.5, -.5]
        old = m.distance.copy()
        events = m.r_event.copy()
        self.assertFalse(m._buffered_records(2, z))
        np.testing.assert_array_equal(old, m.distance)
        np.testing.assert_array_equal(events, m.r_event)
        reference(z, None, 2, old, events)
        m.contacts(2, z)
        np.testing.assert_array_equal(m.distance, old)
        np.testing.assert_array_equal(m.r_event, events)

    def test_empty_then_nonlocal_breach_and_dense_fallback(self):
        n = 65
        z = np.zeros((6, n, 3))
        z[:, :, 0] = np.arange(n)
        m = monitor(n, limit=.25)
        m.contacts(0, z)
        z *= 3.
        m.contacts(1, z)
        self.assertEqual(len(m.contact_buffer[2]), 0)
        z[5, -1, 0] = .25
        m.contacts(2, z)
        self.assertEqual(m.distance[0], .25)
        z[5, -1, 0] = np.nextafter(.25, 0.)
        with self.assertRaisesRegex(ValueError, 'Contact below minContactA'):
            m.contacts(3, z)
        self.assertEqual(m.r_event[0].tolist(), [3, 1, 2, n-1])
        m = monitor(n)
        m.contacts(0, z)
        z.fill(0.)
        m.contacts(1, z)
        self.assertTrue(m.buffer_disabled)
        self.assertIsNone(m.contact_buffer)
        np.testing.assert_array_equal(m.distance, np.zeros(n))
        self.assertTrue(np.all(m.r_event[:, 3] != np.arange(n)))


if __name__ == '__main__':
    unittest.main()
