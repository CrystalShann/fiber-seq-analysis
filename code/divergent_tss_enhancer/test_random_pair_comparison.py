"""Boundary and scientific invariants for the matched-pair analysis."""
import unittest
import numpy as np
import pandas as pd
from compare_random_pairs import blocks, overlap50, RUN
from compare_random_pairs_report import overlaps, bh, paired_test


class ComparisonTests(unittest.TestCase):
    def test_fibertools_sentinels(self):
        row='chr1 100 500 read 0 + 100 500 0 4 0,150,120,1 0,20,200,399'.split()
        self.assertEqual(blocks(row,'nuc'),[(120,270),(300,420)])

    def test_hmm_first_and_last_are_real(self):
        row='chr1 100 500 read 100 500 0 3 0,50,380 20,30,20'.split()
        self.assertEqual(blocks(row,'hmm'),[(100,120),(150,180),(480,500)])

    def test_half_open_and_exact_half(self):
        self.assertFalse(overlap50((0,10),(10,20)))
        self.assertTrue(overlap50((0,10),(5,15),True))
        self.assertFalse(overlap50((0,10),(6,16),True))

    def test_short_motif_denominators(self):
        fp=np.array([[0,30]]);motif=np.array([[10,18]])
        a,b,c=overlaps(fp,motif)
        self.assertTrue(a[0,0]);self.assertFalse(b[0,0]);self.assertFalse(c[0,0])

    def test_empty_motifs(self):
        a,b,c=overlaps(np.array([[0,20]]),np.empty((0,2)))
        self.assertEqual(a.shape,(1,0));self.assertFalse(a.any())

    def test_bh_and_zero_difference(self):
        np.testing.assert_allclose(bh([.01,.04,.03]),[.03,.04,.04])
        result=paired_test(np.ones(10),np.ones(10),np.random.default_rng(1),99)
        self.assertEqual(result['p'],1);self.assertEqual(result['difference'],0)

    @unittest.skipUnless((RUN/'regions.tsv').exists(),'No saved cohort')
    def test_saved_matching(self):
        r=pd.read_csv(RUN/'regions.tsv',sep='\t')
        for _,g in r.groupby('match_id'):
            self.assertEqual(set(g.group),{'divergent','random_pair'})
            d=g[g.group=='divergent'].iloc[0];c=g[g.group=='random_pair'].iloc[0]
            self.assertEqual(d.chrom,c.chrom)
            self.assertLessEqual(abs(d.distance-c.distance),max(30,.2*c.distance))
            self.assertLessEqual(abs(d.gc-c.gc),.05000001)
        for _,g in r.groupby('chrom'):
            g=g.sort_values('start')
            self.assertTrue(np.all(g.start.to_numpy()[1:]>=g.end.to_numpy()[:-1]))

    @unittest.skipUnless((RUN/'reads.tsv.gz').exists(),'No extracted reads')
    def test_coverage_and_read_identity(self):
        r=pd.read_csv(RUN/'reads.tsv.gz',sep='\t')
        regions=pd.read_csv(RUN/'regions.tsv',sep='\t')
        self.assertFalse(r.RID.duplicated().any())
        self.assertLessEqual(r.groupby(['region_id','sample_name']).size().max(),10)
        z=r.merge(regions[['region_id','start','end']],on='region_id')
        self.assertTrue(((z.read_start<=z.start)&(z.read_end>=z.end)).all())


if __name__=='__main__':
    unittest.main()
