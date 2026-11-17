"""Gate a fixture comparison before its contrast is read.

Replaces the "is the file there?" check used on 10-31/11-01, which could not tell a fresh score from a stale one
left behind by a killed build (the HFF restart left P5_s2 artefacts that happened to be overwritten -- nothing in
the gate would have caught it if they had not been). This checks three things instead of existence:

  convergence  -- every arm was built with hard tolerance ON, from the expected alpha0, and ENDED inside tolerance;
  association  -- every score was written for ITS OWN arm, against one fixture, under one scoring config, and the
                  arms differ in their build inputs exactly where the comparison says they should;
  freshness    -- every score is newer than the build it scores and newer than the restart cutoff, and the fixture
                  has not been touched since.

Every check prints PASS/FAIL and the value it saw, so a pass is auditable rather than asserted. Exit 0 only if all
pass. Checks must be able to fail: `--self-test` re-runs the gate with a deliberately wrong alpha0 and cutoff and
confirms it rejects.

    check_arm_gate.py --runs <dir> --arms P5_s0,P5_s1,... --alpha0 2.0008 --target 1.0 \
        --not-before 2026-11-01T01:00:00Z --fixture <fixture>/evaluation.h5ad
"""
import argparse
import datetime
import hashlib
import json
import sys
import time
from pathlib import Path


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for blk in iter(lambda: f.read(1 << 20), b''):
            h.update(blk)
    return h.hexdigest()


def mtime(p: Path) -> float:
    return p.stat().st_mtime


def parse_utc(s: str) -> float:
    """ISO-8601 with 'Z', '+00:00' or no offset (assumed UTC) -> epoch seconds.

    Timezone-aware on purpose: mktime/time.timezone gets this wrong by an hour under DST, which made the gate
    reject scores that were plainly newer than their builds.
    """
    t = datetime.datetime.fromisoformat(s.strip().replace('Z', '+00:00'))
    if t.tzinfo is None:
        t = t.replace(tzinfo=datetime.timezone.utc)
    return t.timestamp()


def yaml_scalar(p: Path, key: str) -> str | None:
    for line in p.read_text().splitlines():
        if line.startswith(f'{key}:'):
            return line.split(':', 1)[1].strip()
    return None


class Gate:
    def __init__(self) -> None:
        self.failed = 0
        self.rows: list[tuple[bool, str, str]] = []

    def check(self, ok: bool, what: str, saw: object = '') -> bool:
        self.rows.append((bool(ok), what, str(saw)))
        if not ok:
            self.failed += 1
        return bool(ok)

    def report(self) -> int:
        w = max(len(r[1]) for r in self.rows)
        for ok, what, saw in self.rows:
            print(f'{"PASS" if ok else "FAIL"}  {what:<{w}}  {saw}')
        print()
        if self.failed:
            print(f'GATE FAILED: {self.failed} check(s) failed. Do not read the contrast until this is resolved.')
        else:
            print(f'GATE PASSED: {len(self.rows)} checks, convergence + association + freshness.')
        return 1 if self.failed else 0


def run_gate(runs: Path, arms: list[str], alpha0: float, target: float, tolerance: float,
             not_before: float | None, fixture: Path | None, logs: Path | None) -> int:
    g = Gate()
    reports: dict[str, dict] = {}
    metas: dict[str, dict] = {}
    created: dict[str, float] = {}
    res_sha: dict[str, str] = {}

    for arm in arms:
        d = runs / arm
        rep_p, meta_p = d / 'prediction.build.json', d / 'scorework/score/run_meta.json'
        res_p, par_p = d / 'scorework/score/results.csv', d / 'scorework/score/run_params.yaml'
        if not g.check(rep_p.exists(), f'{arm}: build report present', rep_p):
            continue
        if not g.check(meta_p.exists() and res_p.exists(), f'{arm}: score outputs present', meta_p.parent):
            continue
        rep = reports[arm] = json.loads(rep_p.read_text())
        meta = metas[arm] = json.loads(meta_p.read_text())

        # -- convergence
        ctxs = rep.get('contexts', {})
        g.check(len(ctxs) >= 1, f'{arm}: build has a context block', ','.join(ctxs))
        g.check(rep.get('require_tolerance') is True, f'{arm}: built with hard tolerance',
                rep.get('require_tolerance'))
        g.check(abs(float(rep.get('target', -1)) - target) < 1e-9, f'{arm}: calibration target', rep.get('target'))
        g.check(abs(float(rep.get('tolerance', -1)) - tolerance) < 1e-9, f'{arm}: tolerance', rep.get('tolerance'))
        for ctx, c in ctxs.items():
            rounds = c.get('rounds', [])
            if not g.check(bool(rounds), f'{arm}/{ctx}: rounds recorded', len(rounds)):
                continue
            g.check(abs(float(rounds[0]['alpha']) - alpha0) < 1e-9, f'{arm}/{ctx}: alpha0 as pre-registered',
                    rounds[0]['alpha'])
            final = float(rounds[-1]['B_over_claim'])
            g.check(abs(final - target) <= tolerance, f'{arm}/{ctx}: ENDED inside tolerance', f'{final:.4f}')

        # -- association: this score was written for THIS arm, from the right prediction
        outdir = yaml_scalar(par_p, 'outdir') if par_p.exists() else None
        g.check(outdir is not None and Path(outdir).resolve() == (d / 'scorework/score').resolve(),
                f'{arm}: score outdir is this arm', outdir)
        res_sha[arm] = sha(res_p)
        copy_p = runs / f'{arm}.score.results.csv'
        if copy_p.exists():
            g.check(sha(copy_p) == res_sha[arm], f'{arm}: extracted results copy matches score',
                    f'{sha(copy_p)[:12]} vs {res_sha[arm][:12]}')
        sj = runs / f'{arm}.score.json'
        if sj.exists():
            g.check(mtime(sj) >= mtime(res_p), f'{arm}: metric summary newer than results.csv',
                    time.strftime('%FT%TZ', time.gmtime(mtime(sj))))

        # -- freshness: the score came after the build it scores, and after the cutoff
        created[arm] = parse_utc(meta['created_utc'])
        g.check(created[arm] >= mtime(rep_p) - 2, f'{arm}: score newer than its build report',
                f'score {meta["created_utc"]} vs build {time.strftime("%FT%TZ", time.gmtime(mtime(rep_p)))}')
        g.check(mtime(res_p) >= created[arm] - 2, f'{arm}: results.csv newer than score start',
                time.strftime('%FT%TZ', time.gmtime(mtime(res_p))))
        if not_before is not None:
            g.check(created[arm] >= not_before, f'{arm}: score after the cutoff', meta['created_utc'])
        if logs is not None:
            plan, seed = arm.split('_s')
            bl = logs / f'build_{plan}_s{seed}.log'
            if g.check(bl.exists(), f'{arm}: build log present', bl.name):
                g.check(mtime(bl) <= created[arm] + 2, f'{arm}: build log predates its score',
                        time.strftime('%FT%TZ', time.gmtime(mtime(bl))))

    if len(reports) < len(arms):
        return g.report()

    # -- association across arms: one fixture, one scoring config, distinct outputs
    for key, label in [('source_fingerprint', 'fixture fingerprint'), ('config_digest', 'scoring config digest'),
                       ('anchor_semantic_identity', 'anchor identity'), ('source', 'evaluation source path')]:
        vals = {metas[a].get(key) for a in arms}
        g.check(len(vals) == 1, f'all arms share one {label}', next(iter(vals)) if len(vals) == 1 else vals)

    g.check(len(set(res_sha.values())) == len(arms), 'every arm has a distinct results.csv',
            f'{len(set(res_sha.values()))} distinct of {len(arms)}')

    groups: dict[str, list[str]] = {}
    for a in arms:
        groups.setdefault(a.split('_s')[0], []).append(a)
    sig: dict[str, set] = {}
    for grp, members in groups.items():
        fps, seeds = set(), set()
        for a in members:
            ins = reports[a].get('inputs', {})
            fps.add(tuple(sorted((c, k, v['sha256']) for c, d in ins.items() for k, v in d.items())))
            seeds.add(reports[a].get('emitter', {}).get('seed'))
        g.check(len(fps) == 1, f'{grp}: all seeds share one set of build inputs', f'{len(fps)} distinct')
        g.check(len(seeds) == len(members), f'{grp}: seeds distinct', sorted(seeds))
        sig[grp] = seeds
        if fps:
            sig[f'{grp}#inputs'] = next(iter(fps))
    gl = list(groups)
    for i, x in enumerate(gl):
        for y in gl[i + 1:]:
            g.check(sig.get(f'{x}#inputs') != sig.get(f'{y}#inputs'),
                    f'{x} vs {y}: build inputs actually differ', 'differ')
            g.check(sig[x] == sig[y], f'{x} vs {y}: same seed set (paired)', sorted(sig[x]))

    if fixture is not None:
        g.check(fixture.exists(), 'fixture present', fixture)
        if fixture.exists():
            g.check(mtime(fixture) <= min(created.values()) + 2, 'fixture untouched since the earliest score',
                    time.strftime('%FT%TZ', time.gmtime(mtime(fixture))))
    return g.report()


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument('--runs', type=Path, required=True, help='directory holding <arm>/ run dirs')
    p.add_argument('--arms', required=True, help='comma-separated arm names, e.g. P5_s0,P5_s1,P10_s0,P10_s1')
    p.add_argument('--alpha0', type=float, required=True, help='the alpha every arm must have started from')
    p.add_argument('--target', type=float, default=1.0)
    p.add_argument('--tolerance', type=float, default=0.008)
    p.add_argument('--not-before', default=None, help='reject scores created before this UTC time')
    p.add_argument('--fixture', type=Path, default=None, help='evaluation.h5ad: must predate every score')
    p.add_argument('--logs', type=Path, default=None, help='directory holding build_<plan>_s<seed>.log')
    p.add_argument('--self-test', action='store_true',
                   help='also prove the gate can fail: re-run with a wrong alpha0 and a future cutoff')
    a = p.parse_args()
    arms = [x for x in a.arms.split(',') if x]
    nb = parse_utc(a.not_before) if a.not_before else None
    rc = run_gate(a.runs, arms, a.alpha0, a.target, a.tolerance, nb, a.fixture, a.logs)
    if a.self_test:
        print('\n--- self-test: the same arms with a wrong alpha0 and a future cutoff must FAIL ---')
        bad = run_gate(a.runs, arms, a.alpha0 + 0.5, a.target, a.tolerance,
                       time.time() + 3600, a.fixture, a.logs)
        if bad == 0:
            print('SELF-TEST FAILED: the gate passed inputs it should have rejected.')
            rc = 1
        else:
            print('self-test ok: the gate rejects wrong alpha0 / stale scores, so a PASS above is meaningful.')
    sys.exit(rc)


if __name__ == '__main__':
    main()
