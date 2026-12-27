"""Integration tests using the standalone entry point, from an empty directory."""
import http.client
import json
import socket
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class SkyDemo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        with socket.socket() as sock:
            sock.bind(('127.0.0.1', 0))
            cls.port = sock.getsockname()[1]
        proc = subprocess.Popen([sys.executable, '-B', str(ROOT / 'atlas.py'), '--port', str(cls.port)],
                                cwd=work.name, stdout=subprocess.PIPE, text=True)
        cls.addClassCleanup(proc.stdout.close)
        cls.addClassCleanup(proc.wait, timeout=10)
        cls.addClassCleanup(proc.terminate)
        if 'Synthetic sky' not in proc.stdout.readline():
            raise RuntimeError('Synthetic sky failed to start')

    def api(self, path, request=None, expected=200):
        conn = http.client.HTTPConnection('127.0.0.1', self.port, timeout=20)
        try:
            if request is None:
                conn.request('GET', path)
            else:
                conn.request('POST', path, json.dumps(request), {'Content-Type': 'application/json'})
            r = conn.getresponse()
            body = r.read()
            self.assertEqual(r.status, expected, body[:160])
            return json.loads(body) if 'json' in r.getheader('Content-Type') else body
        finally:
            conn.close()

    def test_field_and_inspector_agree(self):
        field, meta = self.api('/field'), self.api('/meta')
        settings = dict(name='expansion', method=1, prior='Flat', b=1)
        self.assertIn(b'field.js', self.api('/'))
        self.assertIn(b'renderField', self.api('/field.js'))
        self.assertEqual(field['ids'], self.api('/events', settings)['ids'])
        self.assertEqual(field['first'], meta['first'])
        self.assertTrue(all(k.startswith('SIM-') for k in field['ids']))
        for source, (band, *_rest) in meta['examples'].items():
            d = self.api('/detail', dict(settings, id=source, b=band))
            np.testing.assert_allclose(field['flux'][field['ids'].index(source)], d['flux'])
            np.testing.assert_allclose(np.add(d['native'], d['noise']), d['flux'])
            if source == field['first']:
                self.assertTrue(d['P'] and d['D'])
                self.assertEqual(band, 1)
                self.assertLessEqual(d['low']['z'], 2.5)

    def test_methods_and_prior(self):
        key = self.api('/meta')['first']
        for method, prior in [(0,'Flat'), (1,'Flat'), (2,'Flat'), (3,'Flat'), (1,'EM')]:
            p = dict(name='expansion', b=1, method=method, prior=prior, id=key)
            d = self.api('/detail', p)
            self.assertEqual(d['peak'], d['fit']['z'])
            self.assertEqual(len(d['fit']['model']), 6)
            y = np.asarray(d['distribution'])
            self.assertAlmostEqual(np.trapezoid(y, dx=.025, axis=1).sum(), 1.)
            self.assertTrue(0 <= d['q'] <= 1)
            for alt in d['fit']['basis']:
                self.assertGreaterEqual(alt['coefficient'], 0)

    def test_detection_denominators_and_transfers(self):
        req = dict(name='census', prior='Flat', b=1, method=1)
        for branch, code in [('union','E'), ('both','E_intersection')]:
            s = self.api('/selection', dict(req, branch=branch))
            self.assertEqual(s['sample'], code)
            self.assertEqual(s['total'], 4*s['galaxies'])
            self.assertEqual(sum(row['targets'] for row in s['mag']), s['target'])
            self.assertEqual(sum(row['detected'] for row in s['mag']), s['detTarget'])
            hits = sum(row['hits'] for row in s['mag'])
            row = s['rows'][branch]
            self.assertAlmostEqual(row['recall'], hits/s['detTarget'])
            self.assertAlmostEqual(row['recovery'], hits/s['target'])
            self.assertEqual(self.api('/population', dict(domain='sim', method=1, sample=code,
                                                          width=1000))['n'], row['n'])
        q = self.api('/selection', dict(req, **self.api('/meta')['tuned']))
        self.assertEqual(q['sample'], 'F')
        self.assertAlmostEqual(q['points']['F']['f2'], max(x['f2'] for x in q['curves']
                               if x['branch']=='P' and x['rule']=='q'))

    def test_em_fixed_sample_and_normalization(self):
        for domain in ('sim', 'real'):
            for width in self.api('/meta')['widths']:
                r = self.api('/population', dict(domain=domain, method=1, sample='E', width=width))
                self.assertGreater(r['parent'], r['n'])
                self.assertEqual(r['ref'] is None, domain == 'real')
                np.testing.assert_allclose(np.sum(r['mass'], axis=1), 1.)
                np.testing.assert_allclose(np.sum(r['pi'], axis=1), 1.)
                np.testing.assert_allclose(np.sum(np.array(r['mass'])[:, :10], axis=1), r['metrics']['tail'])
                self.assertGreaterEqual(min(np.diff(r['objective'])), -1.e-8)
                self.assertEqual(len(r['mass']), r['steps']+1)

    def test_only_app_resources_are_served(self):
        for path in ['/config.json', '/cache', '/field.js/../atlas.py', '/synthetic.py']:
            self.api(path, expected=404)
        self.api('/detail', dict(name='expansion', method=1, prior='Flat', b=1, id='bad'), 400)
        self.api('/population', dict(domain='real', method=0, sample='E', width=250), 400)
