import copy
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing'/'scripts'))
from run_v221_cht_benchmark import acceptance_checks,OUTPUT_SURFACES


class ChtAcceptanceTests(unittest.TestCase):
    def test_geometry_type_name_quality_and_count_contract(self):
        metrics={'cells':8779,'cell_zones':2,'minimum_orthogonal_quality':.51,
                 'minimum_volume_m3':1e-11,'total_volume_m3':4.8e-6}
        evidence={'passed':True,'counts':{'cells':8779,'encoded_cell_types':{'4':1632,'7':7147}},
                  'surfaces':dict.fromkeys(OUTPUT_SURFACES),
                  'cell_regions':[{'name':'fluid','type':'fluid'},{'name':'solid','type':'solid'}]}
        self.assertTrue(all(acceptance_checks(metrics,evidence).values()))
        for key,val in [('cells',1000000),('cell_zones',1),('minimum_orthogonal_quality',.09),
                        ('minimum_volume_m3',0),('total_volume_m3',4e-6)]:
            bad=dict(metrics);bad[key]=val
            self.assertFalse(all(acceptance_checks(bad,evidence).values()))
        bad=copy.deepcopy(evidence);bad['cell_regions'][1]['type']='fluid'
        self.assertFalse(acceptance_checks(metrics,bad)['region_name_type_contract'])
        bad=copy.deepcopy(evidence);bad['surfaces']['solid_ymin:2']=bad['surfaces'].pop('solid_ymin:1')
        self.assertFalse(acceptance_checks(metrics,bad)['output_name_contract'])


if __name__=='__main__':unittest.main()
