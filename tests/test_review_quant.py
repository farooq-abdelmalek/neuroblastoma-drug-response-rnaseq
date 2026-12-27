"""Regression checks for the archived Phase 7 evidence."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import review_quant as review


class ReviewTests(unittest.TestCase):
    def setUp(self):
        self.data = review.load()
        self.first = review.batch.RUNS[1]
        self.report = self.data['reports'][self.first]

    def test_table_and_read_totals(self):
        rows = review.check(self.data)
        self.assertEqual(review.table(rows), review.TABLE.read_text(encoding='utf8'))
        self.assertEqual([sum(r[k] for r in rows) for k in ('mapped', 'decoy', 'remaining')],
                         [316130867, 809383, 23254063])
        highest = sorted(rows, key=lambda r: r['top100_pct'])[-4:]
        self.assertEqual({(r['drug'], r['hours']) for r in highest}, {('HCI2509', 24)})
        self.assertEqual({r['lane'] for r in highest}, {1, 2})

    def test_missing_share(self):
        self.data['transcript_concentration'].pop(self.first)
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            review.check(self.data)

    def test_mislabelled_library(self):
        self.report['recipe']['lane'] = '2'
        with self.assertRaisesRegex(ValueError, 'recipe'):
            review.check(self.data)

    def test_edited_mapping(self):
        self.report['mapping']['remaining'] += 1
        with self.assertRaisesRegex(ValueError, 'mapping totals'):
            review.check(self.data)

    def test_impossible_top_ten(self):
        self.data['transcript_concentration'][self.first]['top_10_percent'] = 99
        with self.assertRaisesRegex(ValueError, 'concentration'):
            review.check(self.data)

    def test_edited_runtime(self):
        self.report['steps']['quant']['command'][-1] = '--changed'
        with self.assertRaisesRegex(ValueError, 'recipe'):
            review.check(self.data)

    def test_local_replay(self):
        def replay(folder, recipe):
            self.assertEqual(recipe['run'], folder.name)
            return self.data['reports'][folder.name]

        def shares(path, _):
            return self.data['transcript_concentration'][path.parent.parent.name]

        with patch.object(review.q.b, 'digest', return_value=self.report['recipe']['map_sha256']), \
             patch.object(review.batch, 'pilot', return_value=self.data['reports'][review.q.RUN]), \
             patch.object(review.batch, 'checked', side_effect=replay) as pilot, \
             patch.object(review.batch, 'saved', side_effect=replay) as saved, \
             patch.object(review.batch, 'concentration', side_effect=shares), patch('builtins.print'):
            review.local(self.data)
            self.assertEqual((pilot.call_count, saved.call_count), (1, 15))
            self.data['transcript_concentration'][self.first] = {'top_10_percent': 99}
            with patch.object(review.batch, 'concentration', return_value={}):
                with self.assertRaisesRegex(ValueError, 'concentration'):
                    review.local(self.data)


if __name__ == '__main__':
    unittest.main()
