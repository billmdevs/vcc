from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def load_module():
    path = Path(__file__).parents[1] / "scripts" / "ops" / "deliver_sequence.py"
    spec = spec_from_file_location("deliver_sequence", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_protected_final_slot_rejects_unknown_candidate():
    mod = load_module()
    assert not mod.final_slot_is_safe({}, 0.2066, 0.20357665036171024, 'anchor-r4')


def test_protected_final_slot_allows_exact_best_restore_after_regression():
    mod = load_module()
    restore = {"known_score": 0.20357665036171024, "known_anchor_version": "anchor-r4"}
    assert mod.final_slot_is_safe(restore, 0.19, 0.20357665036171024, 'anchor-r4')


def test_restore_cannot_replace_a_better_candidate():
    mod = load_module()
    restore = {"known_score": 0.20357665036171024, "known_anchor_version": "anchor-r4"}
    assert not mod.final_slot_is_safe(restore, 0.21, 0.20357665036171024, 'anchor-r4')


def test_restore_from_an_old_anchor_is_not_deterministic():
    mod = load_module()
    restore = {"known_score": 0.20357665036171024, "known_anchor_version": "anchor-r3"}
    assert not mod.final_slot_is_safe(restore, 0.19, 0.20357665036171024, 'anchor-r4')


def test_unprotected_queue_keeps_legacy_behavior():
    mod = load_module()
    assert mod.final_slot_is_safe({}, 0.1, None)


def test_three_entry_conditional_queue_without_floor_is_refused():
    mod = load_module()
    queue = {"entries": [{}, {}, {}], "max_uploads": 2}
    assert "require protect_score_at_least" in mod.queue_policy_error(queue)


def test_protected_queue_requires_a_known_restore():
    mod = load_module()
    queue = {"entries": [{}, {"known_score": 0.19}], "max_uploads": 2,
             "protect_score_at_least": 0.20357665036171024,
             "expected_anchor_version": "anchor-r4"}
    assert "no deterministic restore artifact" in mod.queue_policy_error(queue)


def test_candidate_then_exact_best_restore_is_valid():
    mod = load_module()
    queue = {"entries": [{}, {"known_score": 0.20357665036171024,
                              "known_anchor_version": "anchor-r4"}], "max_uploads": 2,
             "protect_score_at_least": 0.20357665036171024,
             "expected_anchor_version": "anchor-r4"}
    assert mod.queue_policy_error(queue) is None


def test_protected_queue_requires_anchor_version():
    mod = load_module()
    queue = {"entries": [{}, {"known_score": 0.20357665036171024}], "max_uploads": 2,
             "protect_score_at_least": 0.20357665036171024}
    assert "require expected_anchor_version" in mod.queue_policy_error(queue)


def test_slow_scoring_still_reaches_the_conditional_restore(tmp_path, monkeypatch):
    """A client-side submit timeout must not end the run: the candidate keeps scoring server-side,
    the board poll picks it up, and the protected restore still runs if it regressed (10-06 incident)."""
    import json
    import subprocess
    d = load_module()

    art_a, art_e = tmp_path / 'cand.vcc', tmp_path / 'best.vcc'
    art_a.write_bytes(b'candidate')
    art_e.write_bytes(b'best')
    anchor = 'vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4'
    q = {'not_before': '2000-01-01T00:00:00Z', 'expires_at': '2999-01-01T00:00:00Z', 'team_id': 'T',
         'expected_entry': 'E0', 'max_uploads': 2, 'protect_score_at_least': 0.2, 'expected_anchor_version': anchor,
         'entries': [{'path': str(art_a), 'sha256': d.sha256(art_a), 'model_name': 'cand'},
                     {'path': str(art_e), 'sha256': d.sha256(art_e), 'model_name': 'best', 'only_if_previous_below': 0.2,
                      'known_score': 0.2, 'known_anchor_version': anchor}]}
    (tmp_path / 'queue.json').write_text(json.dumps(q))
    board = [{'id': 'E0', 'status': 'published', 'score_avg': 0.2, 'anchor_version': anchor}]
    submits = []

    def fake_run(cmd, **kw):
        submits.append(cmd[3])
        if len(submits) == 1:          # candidate: the client gives up waiting, scoring continues
            board.append({'id': 'C1', 'status': 'published', 'score_avg': 0.19, 'anchor_version': anchor})
            raise subprocess.TimeoutExpired(cmd, kw.get('timeout'))
        board.append({'id': 'E2', 'status': 'published', 'score_avg': 0.2, 'anchor_version': anchor})
        return subprocess.CompletedProcess(cmd, 0, stdout='{}', stderr='')

    monkeypatch.setattr(d, 'team_entry', lambda team: board[-1])
    monkeypatch.setattr(d, 'native', lambda code, timeout=120: {'limit_reached': False})
    monkeypatch.setattr(d.subprocess, 'run', fake_run)
    monkeypatch.setattr(d.time, 'sleep', lambda s: None)
    monkeypatch.setattr('sys.argv', ['deliver_sequence.py', str(tmp_path)])
    d.main()
    events = [r['event'] for r in json.loads((tmp_path / 'receipts.json').read_text())]
    assert submits == [str(art_a), str(art_e)]
    assert 'submit_wait_timeout' in events and events[-1] == 'done'
