"""Regression tests for decision-anchor and uncertainty errors found in review."""
import unittest
import pandas as pd
from dtaa_audit.core import load_spec, build_registry, compute_indices, detect_issues, audit_report

def registry(*entries):
    rows=[]
    for i,(timing,shared,access,role) in enumerate(entries):
        rows.append(dict(variable_id=f'V{i}',dataset='test',raw_column=f'x{i}',
                         timing_class=timing,shared=shared,clinically_accessible=access,
                         causal_role=role,in_model=1,missing_pct=0))
    return build_registry(pd.DataFrame(rows))

class AnchorTests(unittest.TestCase):
    def test_unshared_stays_temporally_available(self):
        r=registry(('unobserved',0,1,'confounder_unshared'))
        for dp in ('T0','T1'):
            i=compute_indices(r,decision_point=dp)
            self.assertEqual((i['DAI_C'],i['DAI_D'],i['PAVR']),(1,0,0))
    def test_uncertain_never_counts_as_post_decision(self):
        r=registry(('timing_unclear',1,'U','candidate_timing_unclear'))
        for dp in ('T0','T1'):
            i=compute_indices(r,decision_point=dp)
            self.assertEqual((i['PAVR'],i['PUR']),(0,1))
            self.assertNotIn('S1_post_decision_in_model',[x['type'] for x in detect_issues(r,dp)])
    def test_post_roles_do_not_hide_timing(self):
        for role in ('mediator','outcome_descendant_predictor','candidate_predictor','intra_procedural'):
            r=registry(('post_decision',1,0,role))
            self.assertEqual(compute_indices(r)['PAVR'],1)
            self.assertEqual(compute_indices(r,decision_point='T1')['PAVR'],0)
    def test_later_access_override_remains_separate(self):
        r=registry(('T1_available',1,0,'candidate_predictor'))
        r['clinically_accessible_T1']=0
        i=compute_indices(r,decision_point='T1')
        self.assertEqual((i['DAI_C'],i['DAI_D'],i['PAVR']),(0,1,0))
    def test_three_late_classes_use_same_anchor(self):
        r=registry(*[(t,1,0,'post_decision_predictor') for t in ('T1_available','T1_intra','post_decision')])
        i=compute_indices(r,decision_point='T1')
        self.assertEqual((i['DAI_C'],i['PAVR']),(1,0))
        self.assertEqual(detect_issues(r,'T1'),[])
    def test_unknown_shared_supported(self):
        r=registry(('T0_available','U',1,'candidate_predictor'))
        i=compute_indices(r)
        self.assertEqual((i['DAI_C'],i['DAI_D'],i['PAVR']),(1,0,0))
        self.assertEqual(r.iloc[0]['D4_reproducibility'],'shared_status_uncertain')
    def test_csv_mixed_numeric_states(self):
        r=registry(('T0_available','1','1','candidate_predictor'),('timing_unclear','1','U','candidate_timing_unclear'))
        self.assertEqual(compute_indices(r)['DAI_C'],0.5)
    def test_nonpredictor_excluded_from_denominator(self):
        r=registry(('T0_available',1,1,'candidate_predictor'),('outcome',1,0,'outcome'))
        i=compute_indices(r)
        self.assertEqual((i['n_model_predictors'],i['n_nonpredictor_model_entries_excluded']),(1,1))
    def test_invalid_anchor_rejected(self):
        r=registry(('T0_available',1,1,'candidate_predictor'))
        with self.assertRaises(ValueError):compute_indices(r,decision_point='TYPO')
    def test_duplicate_id_rejected(self):
        r=registry(('T0_available',1,1,'candidate_predictor'))
        with self.assertRaises(ValueError):load_spec(pd.concat([r,r]))
    def test_input_not_mutated_and_missingness_not_invented(self):
        r=registry(('T0_available',1,1,'candidate_predictor'))
        r=r.drop(columns=['clinically_accessible','missing_pct'])
        original=r.copy(deep=True)
        built=build_registry(r)
        pd.testing.assert_frame_equal(r,original)
        self.assertEqual(built.iloc[0]['D4_reproducibility'],'missingness_not_reported')
    def test_report_identifies_both_anchors(self):
        r=registry(('post_decision',1,0,'post_decision_predictor'))
        s=audit_report(r)
        self.assertIn('T0: PAVR=1.0',s)
        self.assertIn('T1: PAVR=0.0',s)
    def test_mediator_flag_depends_on_estimand(self):
        r=registry(('post_decision',1,0,'mediator'))
        self.assertNotIn('S2_mediator_for_total_effect',[x['type'] for x in detect_issues(r,estimand='prediction')])

if __name__=='__main__':unittest.main()
