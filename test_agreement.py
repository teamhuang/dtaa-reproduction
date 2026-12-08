import unittest
import math
import pandas as pd
from multi_rater_agreement import fleiss_from_df,krippendorff_alpha,cohen_kappa

class AgreementTests(unittest.TestCase):
    def test_fleiss_hand_calculation(self):
        r=pd.DataFrame([['a','a','a'],['b','b','b'],['a','a','b'],['b','b','a']])
        self.assertAlmostEqual(fleiss_from_df(r),1/3)
    def test_alpha_hand_calculation(self):
        r=pd.DataFrame([['a','a','a'],['b','b','b'],['a','a','b'],['b','b','a']])
        self.assertAlmostEqual(krippendorff_alpha(r),7/18)
    def test_unpairable_unit_does_not_change_alpha(self):
        r=pd.DataFrame([['a','a','a'],['b','b','b'],['a','a','b'],['b','b','a']])
        self.assertAlmostEqual(krippendorff_alpha(r),krippendorff_alpha(pd.concat([r,pd.DataFrame([['x',None,None]])])))
    def test_cohen_hand_calculation(self):
        k,a=cohen_kappa(pd.Series(['a','a','b','b']),pd.Series(['a','b','b','b']))
        self.assertEqual((k,a),(.5,.75))
    def test_degenerate_cohen_is_undefined(self):
        k,a=cohen_kappa(pd.Series(['a','a']),pd.Series(['a','a']))
        self.assertTrue(math.isnan(k));self.assertEqual(a,1)
    def test_incomplete_fleiss_matrix_rejected(self):
        with self.assertRaises(ValueError):fleiss_from_df(pd.DataFrame([['a',None],['a','b']]))

if __name__=='__main__':unittest.main()
