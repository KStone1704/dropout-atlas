"""Exercise the actual app and its numerical invariants using only temporary toy inputs."""
import http.client
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from core import Bag, Z, colors, linear, preset, prior_fit, quad
from pz import discrete, combinations


class Numerics(unittest.TestCase):
    def test_affine_quadrature_and_bins(self):
        # An affine PDF over 0..15, integrated across off-grid window boundaries.
        f = Z * 2 / 225
        self.assertAlmostEqual((f @ quad()).sum(), 1.)
        self.assertAlmostEqual(f @ linear(Z, 6.15, 7.69), (7.69**2 - 6.15**2) / 225)
        self.assertAlmostEqual(f @ linear(Z, 0, 15, True), 10.)

    def test_weighted_em(self):
        score = np.array([[.95, .05], [.25, .75], [.35, .65]])
        weights = np.array([3., 1., 1.])
        h = prior_fit(score, weights, np.ones(2))
        np.testing.assert_allclose(h['pi'][1], weights @ score / weights.sum())
        np.testing.assert_allclose(h['pi'].sum(axis=1), 1.)
        self.assertGreaterEqual(np.diff(h['objective']).min(), -1e-12)
        with self.assertRaises(ValueError):
            prior_fit(np.zeros((3, 2)), weights, np.ones(2))

    def test_missing_band_is_not_a_non_detection(self):
        d = Bag(flux=np.array([[0., -1., 20., 20., 16., 13.]] * 2),
                valid=np.ones((2, 6), bool), err=np.ones((2, 6)))
        d.valid[1, 1] = False
        c = colors(d, preset(1))
        self.assertEqual(c.lim.tolist(), [True, False])
        self.assertEqual(c.D.tolist(), [True, False])

    def test_template_profiles(self):
        grid = np.eye(3)[None]
        y = np.array([1., 2., -1.])
        single, amp = discrete(grid, y, np.ones(3))
        mixed, coef = combinations(grid, y, np.ones(3))
        np.testing.assert_allclose(amp, [[1, 2, 0]])
        np.testing.assert_allclose(coef, [[1, 2, 0]])
        self.assertGreater(mixed[0], single.max())


class Walkthrough(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import socket
        with socket.socket() as sock:
            sock.bind(('127.0.0.1', 0))
            cls.port = sock.getsockname()[1]
        cls.proc = subprocess.Popen([sys.executable, '-B', str(ROOT / 'atlas.py'), '--legacy-demo',
                                     '--port', str(cls.port)], stdout=subprocess.PIPE, text=True)
        cls.addClassCleanup(cls.stop)
        if 'Synthetic example' not in cls.proc.stdout.readline():
            raise RuntimeError('Server did not start')
        cls.s = dict(name='virtual', b=1, method=1, prior='Flat')

    @classmethod
    def stop(cls):
        import signal
        if cls.proc.poll() is None:
            cls.proc.send_signal(signal.SIGINT)
        cls.proc.wait(timeout=10)
        cls.proc.stdout.close()

    def fetch(self, path, data=None, status=200):
        conn = http.client.HTTPConnection('127.0.0.1', self.port, timeout=20)
        try:
            if data is None:
                conn.request('GET', path)
            else:
                conn.request('POST', path, json.dumps(data), {'Content-Type': 'application/json'})
            response = conn.getresponse()
            self.assertEqual(response.status, status, path)
            return json.loads(response.read())
        finally:
            conn.close()

    def test_demo_scope(self):
        meta = self.fetch('/meta')
        self.assertEqual(meta['datasets'], ['virtual'])
        self.assertTrue(meta['demo'])
        self.assertEqual(len(meta['methods']), 2)
        self.fetch('/config.json', status=404)
        self.fetch('/report.html', status=404)
        self.fetch('/events', self.s | dict(name='expansion'), 400)
        self.fetch('/events', self.s | dict(method=2), 400)

    def test_union_and_inspection(self):
        result = self.fetch('/snapshot', self.s)
        rows = result['rows']
        self.assertEqual(rows['union']['n'], sum(rows[key]['n'] for key in ('Donly', 'both', 'Ponly')))
        self.assertLessEqual(rows['union']['recovery'], rows['union']['recall'])
        self.assertNotAlmostEqual(rows['union']['hits'] / rows['union']['n'], rows['union']['precision'])
        obj = self.fetch('/detail', self.s | dict(id=result['example'][0]))
        self.assertTrue(obj['selected'])
        self.assertTrue(0 <= obj['q'] <= 1)

    def test_locked_versus_reselected(self):
        fixed = self.fetch('/path', self.s | dict(lock=self.s))
        live = self.fetch('/path', self.s)
        self.assertEqual({r['mask'] for r in fixed['rows']}, {live['rows'][0]['mask']})
        self.assertGreater(len({r['mask'] for r in live['rows']}), 1)
        self.assertEqual(fixed['rows'][0]['n'], live['rows'][0]['n'])
        for row in fixed['rows']:
            self.assertAlmostEqual(sum(row['active']['model']), 1.)
        self.fetch('/path', self.s | dict(lock=self.s, proof={'mask': 'stale'}), 400)

    def test_methods_and_all_windows(self):
        for b in range(4):
            for m in range(2):
                p = self.s | dict(b=b, method=m, prior='EM')
                r = self.fetch('/events', p)
                self.assertEqual(len(r['ids']), len(r['q']))
                self.assertLessEqual(r['detTarget']['n'], r['target']['n'])


if __name__ == '__main__':
    unittest.main()
