import pytest
from scripts.wait_and_submit import verify_board,verify_file,verify_policy
from vcc26.provenance import file_identity


def test_newer_team_entry_prevents_queued_upload():
    with pytest.raises(ValueError,match='changed'):
        verify_board([{'team_id':'ours','id':'new-entry','status':'published','score_avg':.2}],'ours','old-entry')


def test_missing_team_prevents_queued_upload():
    with pytest.raises(ValueError):verify_board([{'team_id':'other','id':'leader','score_avg':.3}],'ours','expected')


def test_board_comparison_uses_published_own_entry():
    assert verify_board([{'team_id':'ours','id':'expected','status':'published','score_avg':.14},{'team_id':'other','id':'leader','score_avg':.29}],'ours','expected')==(.14,.29)


def test_changed_frozen_artifact_prevents_upload(tmp_path):
    p=tmp_path/'prediction.vcc';p.write_bytes(b'original');expected=file_identity(p);p.write_bytes(b'changed')
    with pytest.raises(ValueError,match='changed'):verify_file(expected)


def test_missing_authorization_prevents_queue():
    with pytest.raises(ValueError,match='not authorized'):verify_policy({}, {'sequence_position':2,'user_authorized':False})


def test_repeat_delivery_refused_before_network(tmp_path):
    from scripts.submit_receipt import run
    (tmp_path/'prep.json').write_text('{}');(tmp_path/'decision.json').write_text('{}');(tmp_path/'delivery.json').write_text('{}')
    with pytest.raises(FileExistsError,match='already exists'):run(tmp_path,'model','description')
