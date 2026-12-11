import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'auto-meshing/scripts'))
from run_native_affine_hexcore import check_native, retired_prism_cap_id
from run_v221_native_affine_benchmark import wall_status

def transcript(notice='', after_check=''):
    return ('> /file/read-mesh "case.cas.h5"\n'+notice+
            '\n> /mesh/check-mesh\nminimum volume: 1e-12.\nChecking face handedness.\n'+
            after_check+'\nDone.\n> /file/write-mesh "mesh.msh.h5"\n')

def test_retired_zone_notice_requires_known_id_and_import_scope():
    text=transcript('Warning: zone 9 does not exist')
    check_native(text,text,'/mesh/check-mesh',True,{},(9,11))
    with pytest.raises(RuntimeError):
        check_native(text,text,'/mesh/check-mesh',True,{},(11,))
    text=transcript(after_check='Warning: zone 9 does not exist')
    with pytest.raises(RuntimeError):
        check_native(text,text,'/mesh/check-mesh',True,{},(9,11))

def test_cap_notice_requires_explicit_retirement_and_import_scope():
    notice = 'Warning: zone 8 does not exist'
    text = transcript(notice)
    retired = (9, 11, 8)
    check_native(text, text, '/mesh/check-mesh', True, {}, retired)
    with pytest.raises(RuntimeError, match='unexpected native notices'):
        check_native(text, text, '/mesh/check-mesh', True, {}, (9, 11))
    for out_of_scope in (notice + '\n' + transcript(), transcript(after_check=notice), transcript() + notice):
        with pytest.raises(RuntimeError, match='unexpected native notices'):
            check_native(text, out_of_scope, '/mesh/check-mesh', True, {}, retired)

    final_save = text.replace('case.cas.h5', 'mesh-transfer.msh.h5')
    final_reopen = '> /file/read-case "final.msh.h5"\n' + notice + '\n> /mesh/check\nDone.\n'
    for final, command in ((final_save, '/mesh/check-mesh'), (final_reopen, '/mesh/check')):
        with pytest.raises(RuntimeError, match='unexpected native notices'):
            check_native(final, final, command, False, {})


def test_cap_retirement_requires_same_id_conversion_completed_merge_and_absence():
    raw = [(8, 'prism-cap', 'wall', 'face')]
    converted = [(8, 'prism-cap', 'interior', 'face')]
    normalized = [(146, 'interior-146', 'interior', 'face')]
    merge = ('> /mesh/modify-zones/merge-zones\n\n'
             'Zone(1) [()] interior-146\nZone(2) [()] prism-cap\nZone(3) [()] \n'
             'merged zones into interior-146.\n\n> /mesh/check\nDone.\n')
    assert retired_prism_cap_id(raw, converted, normalized, merge, 'interior-146') == 8
    for bad in (
        ([], converted, normalized, merge),
        (raw, raw, normalized, merge),
        (raw, [(18, 'prism-cap', 'interior', 'face')], normalized, merge),
        (raw, converted, normalized, merge.replace('Zone(2) [()] prism-cap', 'Zone(2) [()] interior-7')),
        (raw, converted, normalized, merge.replace('merged zones into interior-146.', 'merged zones into interior-7.')),
        (raw, converted, normalized, merge.replace('merged zones into', '> /other-command\nmerged zones into')),
        (raw, converted, normalized + [(8, 'interior-8', 'interior', 'face')], merge),
    ):
        with pytest.raises(RuntimeError, match='prism-cap'):
            retired_prism_cap_id(*bad, 'interior-146')


@pytest.mark.parametrize('diagnostic',['3 inverted cells','1 cells with non-positive volume'])
def test_native_bad_count_without_warning_prefix_is_rejected(diagnostic):
    text=transcript(after_check=diagnostic)
    with pytest.raises(RuntimeError):
        check_native(text,text,'/mesh/check-mesh',False,{})

def test_mesh_check_done_without_volume_evidence_is_rejected():
    text=transcript().replace('minimum volume: 1e-12','minimum volume: -1e-12')
    with pytest.raises(RuntimeError):
        check_native(text,text,'/mesh/check-mesh',False,{})

def test_wrapper_rejects_unknown_face_even_if_summary_claims_pass():
    walls={w:{'source_faces':3785,'final_faces':3785,'passed':True,
              'height_contract':{'all_faces_satisfied':True,
                                'face_count_by_status':{'satisfied':3785,'violated':0,'unknown':0}}}
           for w in ('wall_ymin','wall_ymax','wall_zmin','wall_zmax')}
    assert len(wall_status(walls))==4
    walls['wall_ymin']['height_contract']['face_count_by_status']={'satisfied':3784,'violated':0,'unknown':1}
    with pytest.raises(RuntimeError):wall_status(walls)
