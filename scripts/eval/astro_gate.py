"""Enforce the intended A0-vs-A1 contrast on an astrocyte view. Fails loudly; nothing is "expected".

Criteria (Bill, 2026-11-01 06:3x):
  C1  both arms' POOLED outputs (bulk) must be byte-IDENTICAL. A difference, a missing file, or a
      comparison error is a FAILURE -- it means the arms differ in a channel the contrast does not
      intend to vary.
  C2  post-generic outputs (dc2/cell, call_priority) must EXIST for both arms. They are ALLOWED to
      differ.
  C3  at least one post-generic output must ACTUALLY differ. If they are all identical the generic
      had no effect and there is no contrast to interpret.

Exit status 0 only if every criterion passes.
    astro_gate.py <view_dir>        e.g. .../prodpath_astro/both/pp
"""
import hashlib
import json
import sys
from pathlib import Path

POOLED = ['bulk']                      # must match between arms
POST_GENERIC = ['dc2/cell', 'call_priority']   # may differ; at least one must


def digest(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def tree(root):
    """{relative path: sha256} for every file under root, or None if root is missing."""
    root = Path(root)
    if not root.is_dir():
        return None
    return {str(p.relative_to(root)): digest(p) for p in sorted(root.rglob('*')) if p.is_file()}


def compare(a_root, b_root):
    """(status, detail). status in {'identical','differs','missing'}."""
    ta, tb = tree(a_root), tree(b_root)
    if ta is None or tb is None:
        return 'missing', {'A0_present': ta is not None, 'B_present': tb is not None}
    only_a = sorted(set(ta) - set(tb))
    only_b = sorted(set(tb) - set(ta))
    diff = sorted(k for k in set(ta) & set(tb) if ta[k] != tb[k])
    if not (only_a or only_b or diff):
        return 'identical', {'files': len(ta)}
    return 'differs', {'files_A0_only': only_a[:10], 'files_A1_only': only_b[:10],
                       'files_changed': diff[:10], 'n_changed': len(diff),
                       'n_A0_only': len(only_a), 'n_A1_only': len(only_b)}


def main(view):
    view = Path(view)
    a0, a1 = view / 'runs' / 'A0', view / 'runs' / 'A1'
    res, fails = {}, []
    print('view %s' % view)
    for arm in (a0, a1):
        if not arm.is_dir():
            fails.append('C2: arm directory missing: %s' % arm)

    for d in POOLED:
        status, detail = compare(a0 / d, a1 / d)
        res[d] = {'status': status, 'detail': detail, 'requirement': 'identical'}
        print('  [%s] %-14s %s' % ('PASS' if status == 'identical' else 'FAIL', d, status))
        if status != 'identical':
            fails.append('C1: pooled output %r is %s between arms; it must be identical. %s'
                         % (d, status, json.dumps(detail)[:400]))

    differs_any = False
    for d in POST_GENERIC:
        status, detail = compare(a0 / d, a1 / d)
        res[d] = {'status': status, 'detail': detail, 'requirement': 'present; may differ'}
        ok = status in ('identical', 'differs')
        print('  [%s] %-14s %s%s' % ('PASS' if ok else 'FAIL', d, status,
                                     '' if status != 'differs' else
                                     ' (%d files changed)' % detail.get('n_changed', 0)))
        if not ok:
            fails.append('C2: post-generic output %r is missing for an arm. %s'
                         % (d, json.dumps(detail)[:200]))
        differs_any = differs_any or status == 'differs'

    if not differs_any and not any(f.startswith('C2') for f in fails):
        fails.append('C3: no post-generic output differs between arms -- the generic had no effect, '
                     'so A0 and A1 are the same prediction and there is no contrast to interpret.')
        print('  [FAIL] contrast        no post-generic difference')
    elif differs_any:
        print('  [PASS] contrast        at least one post-generic output differs')

    out = view / 'logs' / 'gate.json'
    out.write_text(json.dumps({'view': str(view), 'criteria': res, 'failures': fails,
                               'passed': not fails}, indent=1))
    print('\n%s  (%d failure%s)  -> %s'
          % ('GATE PASS' if not fails else 'GATE FAIL', len(fails),
             '' if len(fails) == 1 else 's', out))
    for f in fails:
        print('  ! %s' % f)
    return 0 if not fails else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
