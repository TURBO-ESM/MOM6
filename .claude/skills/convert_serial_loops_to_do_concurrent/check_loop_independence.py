#!/usr/bin/env python3
"""Classify the serial `do` loop nests of MOM6 subroutines for convert_serial_loops_to_do_concurrent.

Usage: check_loop_independence.py <file.F90> <subroutine>[,<subroutine>...] [--drop-omp | --drop-omp-target]

  --drop-omp         the plan drops CPU OpenMP: an `!$omp` directive (other than `!$omp target`)
                     no longer keeps a loop serial; `!$acc` and `!$omp target` still do
  --drop-omp-target  the plan drops all OpenMP, offload included: no `!$omp` directive keeps a loop
                     serial; `!$acc` still does

For every serial nest (`do a=... ; do b=...` chained on one line, or nested on following lines
with nothing between the `do` statements) prints one of:
  MAP        every iteration writes only its own point: convertible to one `do concurrent`;
             lists the scalar temporaries that must go in DO_LOCALITY(local(...))
  REDUCTION  per-point accumulation over the outermost index: convertible by interchange
             (`do concurrent` over the inner indices, the reduction index serial inside)
  SEQUENTIAL with the reasons; never converted as a whole
Every serial `do` left outside a MAP or REDUCTION nest (the levels of a SEQUENTIAL nest, perfect or
not) then gets a verdict of its own:
  LEVEL-CONCURRENT  iterations over this one index are independent, its body (inner loops
             included) unchanged: it can become `do concurrent` where it stands; lists its
             `local` scalars and the passing level directly inside it that it merges with
  LEVEL-SERIAL      with the reasons; stays a serial `do`
It is deliberately conservative: anything it cannot prove is SEQUENTIAL.  Assumes distinct
array names never alias (true for distinct `%view` pointers of distinct containers and for
distinct dummies).  Derived-type designators (`CS%Kh_bg_xy(I,J)`, `G%IdxCu(I,j)`) are treated as
arrays; a write to a scalar component inside a nest is shared by all iterations, so SEQUENTIAL.
A nest with an `!$omp`/`!$acc` directive on it or inside it is SEQUENTIAL until the plan's
device-directive policy says otherwise.

A scalar is `local` only if every read of it in an iteration follows an assignment in that same
iteration on every path (an assignment under an `if` counts only inside that `if`), it is not read
after the loop before being reassigned (nor at the top of an enclosing loop's next iteration), and
it is not a dummy argument; otherwise it is carried (or a reduction) and the loop stays serial.
A local scratch array (declared in the subroutine with explicit shape; not a dummy, pointer, target,
save, parameter or allocatable) is `local` to a loop, and exempt from the indexing rules, if every
element read in an iteration was written earlier in that iteration on every path -- with constant
subscripts, or the index of an inner serial loop with constant bounds a <= b, which covers a..b after
its enddo -- and every read of it outside the loop lies in another loop, not containing this one,
that likewise reads only what it wrote itself.  Any other subscript, a whole-array reference, or the
array as a call actual disqualifies it (precedent `intz(5)` in the Boole's-rule integrals).
A loop whose bounds are both integer literals (a fixed trip count: quadrature points, stencil
taps) is never converted, alone or as a level of a nest: it is not a box range, and inside a
converted loop it runs serially in each iteration anyway.
An `exit` counts only against the loop it leaves.  A call to a `pure`/`elemental` subroutine of
the same file is analysed through its dummies' intents (`in` reads, `out` writes, `inout` both,
an undeclared intent as `inout`); any other call is SEQUENTIAL."""
import re
import sys

KEYWORDS = {'if', 'then', 'else', 'elseif', 'endif', 'end', 'do', 'enddo', 'cycle', 'and', 'or',
            'not', 'true', 'false', 'abs', 'sqrt', 'max', 'min', 'merge', 'sign', 'atan', 'exp',
            'log', 'real', 'int', 'nint', 'mod', 'huge', 'tiny', 'epsilon', 'present', 'associated',
            'exit', 'call', 'while', 'select', 'case', 'default', 'concurrent', 'return'}
FORBIDDEN = r'\b(return|goto|stop|print|write|read|open|close)\b'
EXIT = r'(?:if\s*\(.*\)\s*)?exit\b'
ASSIGN = r'(?:if\s*\((.*)\)\s*)?((?:[A-Za-z]\w*%)*[A-Za-z]\w*)(\s*\(([^=]*)\))?\s*=(?!=)\s*(.*)$'
DESIGNATOR = r'\s*((?:[A-Za-z]\w*%)*[A-Za-z]\w*)\s*(?:\((.*)\))?\s*'


def code(l):
    return re.sub(r'!.*', '', l)


def statements(lines):
    """(first line index, joined text) per statement, splitting on ';' and joining '&'."""
    out, cur, start = [], '', None
    for n, l in enumerate(lines):
        c = code(l).strip()
        if not c:
            continue
        if start is None:
            start = n
        if cur:
            c = c.lstrip('&').strip()
        if c.endswith('&'):
            cur += c[:-1].rstrip() + ' '
            continue
        for part in (cur + c).split(';'):
            if part.strip():
                out.append((start, part.strip()))
        cur, start = '', None
    return out


def refs(expr):
    """Array references name(args) at depth 0 of their own parentheses, plus bare names."""
    arr, i = [], 0
    for m in re.finditer(r'(?<![%\w])((?:[A-Za-z]\w*%)*[A-Za-z]\w*)\s*\(', expr):
        name, p, d = m.group(1), m.end(), 1
        q = p
        while q < len(expr) and d:
            d += {'(': 1, ')': -1}.get(expr[q], 0)
            q += 1
        arr.append((name, [a.strip() for a in split_args(expr[p:q - 1])]))
    bare = set(re.findall(r'(?<![%\w])([A-Za-z]\w*)\b(?!\s*\()', expr))
    return arr, bare


def split_args(s):
    a, d, c = [], 0, ''
    for ch in s:
        if ch == ',' and d == 0:
            a.append(c)
            c = ''
            continue
        d += {'(': 1, ')': -1}.get(ch, 0)
        c += ch
    a.append(c)
    return a


def split_if(st):
    """('block', cond) for `if (c) then`, ('oneline', cond, stmt) for `if (c) stmt`, else None."""
    m = re.match(r'if\s*\(', st, re.I)
    if not m:
        return None
    p, d = m.end(), 1
    q = p
    while q < len(st) and d:
        d += {'(': 1, ')': -1}.get(st[q], 0)
        q += 1
    rest = st[q:].strip()
    if rest.lower() == 'then':
        return 'block', st[p:q - 1]
    return 'oneline', st[p:q - 1], rest


def pure_table(L):
    """{name: [(dummy, intent), ...]} for every pure/elemental subroutine in the file."""
    tab, cur, intents, args = {}, None, {}, []
    for _, st in statements(L):
        m = re.match(r'((?:(?:pure|elemental|impure|recursive|module)\s+)*)subroutine\s+(\w+)\s*(?:\((.*)\))?\s*$',
                     st, re.I)
        if m:
            pre = m.group(1).lower()
            cur = m.group(2).lower() if ('pure' in pre.split() or 'elemental' in pre.split()) \
                and 'impure' not in pre.split() else None
            args = [a.strip().lower() for a in split_args(m.group(3) or '') if a.strip()]
            intents = {}
            continue
        if cur is None:
            continue
        if re.match(r'end\s+subroutine\b', st, re.I):
            tab[cur] = [(a, intents.get(a, 'inout')) for a in args]
            cur = None
            continue
        if '::' in st:
            m = re.search(r'intent\s*\(\s*(in\s*out|inout|in|out)\s*\)', st.split('::')[0], re.I)
            if m:
                it = re.sub(r'\s', '', m.group(1).lower())
                for n in split_args(st.split('::', 1)[1]):
                    intents[n.split('(')[0].split('=')[0].strip().lower()] = it
    return tab


def call_effects(st, tab):
    """[(actual, intent), ...] for a call to a known pure subroutine, else None."""
    m = re.match(r'call\s+(\w+)\s*\((.*)\)\s*$', st, re.I)
    if not m or m.group(1).lower() not in tab:
        return None
    dummies = tab[m.group(1).lower()]
    names = [d for d, _ in dummies]
    out = []
    for n, a in enumerate(split_args(m.group(2))):
        k = re.match(r'\s*(\w+)\s*=(?!=)(.*)$', a)
        if k:
            if k.group(1).lower() not in names:
                return None
            out.append((k.group(2).strip(), dict(dummies)[k.group(1).lower()]))
        elif n < len(dummies):
            out.append((a.strip(), dummies[n][1]))
        else:
            return None
    for a, it in out:
        if it != 'in' and not re.fullmatch(DESIGNATOR, a):
            return None
    return out


def flow_reads(stmts, tab, declared):
    """Scalars read at a point where no assignment in the same pass through `stmts` definitely
    precedes them.  Block-structured: an assignment inside a `do` counts only until its `enddo`
    (the loop may not run); one inside an `if`/`select` branch counts after the construct only if
    every branch, including an `else`/`case default`, assigns it; one under a one-line `if` never
    counts after that statement.  A branch that ends in `cycle`, `exit` or `return` never reaches the
    end of the construct, so it does not take part."""
    stack, reads = [{'kind': 'base', 'cur': set(), 'br': [], 'else': False, 'dead': False}], []

    def defined(x):
        return any(x in f['cur'] for f in stack)

    def read(text):
        for b in refs(text)[1]:
            b = b.lower()
            if b not in KEYWORDS and not defined(b) and b not in reads:
                reads.append(b)

    def push(kind, names=()):
        stack.append({'kind': kind, 'cur': set(names), 'br': [], 'else': False, 'dead': False})

    def branch(is_else):
        if len(stack) > 1:
            f = stack[-1]
            f['br'].append((f['cur'], f['dead']))
            f['cur'], f['dead'] = set(), False
            f['else'] = f['else'] or is_else

    def close():
        if len(stack) > 1:
            f = stack.pop()
            live = [c for c, d in f['br'] + [(f['cur'], f['dead'])] if not d]
            if f['kind'] == 'branch' and f['else'] and live:
                stack[-1]['cur'] |= set.intersection(*live)

    def one(st, cond):
        low = st.lower()
        si = split_if(st)
        if si and si[0] == 'block':
            read(si[1])
            push('branch')
            return
        if si:
            read(si[1])
            one(si[2], True)
            return
        if re.fullmatch(r'(cycle|exit|return)\b.*', low) and not cond:
            stack[-1]['dead'] = True
        elif re.match(r'else\s*if\b', low):
            branch(False)
            read(st[st.index('(') + 1:st.rindex(')')] if '(' in st else '')
        elif re.match(r'else\b', low):
            branch(True)
        elif re.match(r'(end\s*if|end\s*select|enddo|end\s*do)\b', low):
            close()
        elif re.match(r'select\s+case\b', low):
            read(st[st.index('('):])
            push('branch')
            stack[-1]['first'] = True
        elif re.match(r'case\b', low):
            if stack[-1].pop('first', False):
                stack[-1]['cur'], stack[-1]['dead'] = set(), False
                stack[-1]['else'] = bool(re.match(r'case\s+default\b', low))
            else:
                branch(bool(re.match(r'case\s+default\b', low)))
        elif re.match(r'do\b', low):
            h = header(st)
            if h and h[0] == 'concurrent':
                push('do', h[1])
                p = st.index('(')
                d, q = 1, p + 1
                while q < len(st) and d:
                    d += {'(': 1, ')': -1}.get(st[q], 0)
                    q += 1
                read(re.sub(r'\b\w+\s*=(?!=)', ' ', st[p + 1:q - 1]))
            elif h:
                read(h[2])
                push('do', h[1])
            else:
                read(st[2:])
                push('do')
        elif re.match(r'call\b', low):
            eff = call_effects(st, tab)
            if eff is None:
                read(st[4:])
                return
            for a, it in eff:
                if it != 'out':
                    read(a)
                else:
                    d = re.fullmatch(DESIGNATOR, a)
                    if d.group(2):
                        read(d.group(2))
            for a, it in eff:
                if it != 'in':
                    d = re.fullmatch(DESIGNATOR, a)
                    t = d.group(1).lower()
                    if not d.group(2) and '%' not in t and t not in declared and not cond:
                        stack[-1]['cur'].add(t)
        else:
            m = re.match(ASSIGN, st)
            if m and not m.group(1) and not re.match(r'(if|else|elseif|end|endif|cycle)\b', m.group(2).lower()):
                read(m.group(5) + ' ' + (m.group(4) or ''))
                t = m.group(2).lower()
                if m.group(4) is None and '%' not in t and not cond:
                    stack[-1]['cur'].add(t)
            else:
                read(st)

    for _, st in stmts:
        one(st, False)
    return reads


def exits_here(body):
    """Statements of `body` (a loop's body) that would leave that loop with `exit`."""
    depth, out = 0, []
    for _, st in body:
        low = st.lower()
        if re.match(r'(enddo|end\s*do)\b', low):
            depth -= 1
        elif re.match(r'do\b', low):
            depth += 1
        elif re.match(EXIT, low):
            named = re.search(r'\bexit\s+\w', low)
            if depth == 0 or named:
                out.append(st)
    return out


def norm(x):
    return re.sub(r'\s', '', x).lower()


def array_covered(arr, stmts):
    """True if, in one pass through `stmts`, every element of the scratch array `arr` that is read
    was written earlier in that pass on every path.  A write counts only with constant subscripts
    or subscripts that are the index of an enclosing serial loop with constant bounds a <= b (after
    that loop's enddo it covers every value a..b); block structure as in flow_reads.  Any other
    read subscript, a whole-array reference, or `arr` as a call actual returns False."""
    stack = [{'kind': 'base', 'cur': set(), 'br': [], 'else': False, 'dead': False, 'var': None}]
    ok = [True]

    def cvars():
        return {f['var'][0]: f['var'] for f in stack if f.get('var')}

    def key_ok(args, vs):
        return all(re.fullmatch(r'[+-]?\d+', a) or a in vs for a in args)

    def defined(key):
        if any(key in f['cur'] for f in stack):
            return True
        vs = cvars()
        loopy = [n for n, a in enumerate(key) if a in vs]
        if not loopy:
            return False
        combos = [[]]
        for a in key:
            if a in vs:
                combos = [c + [str(x)] for c in combos for x in range(vs[a][1], vs[a][2] + 1)]
            else:
                combos = [c + [a] for c in combos]
        return all(any(tuple(c) in f['cur'] for f in stack) for c in combos)

    def read(text):
        arrs, bare = refs(text)
        if arr in {b.lower() for b in bare}:
            ok[0] = False
        vs = cvars()
        for name, args in arrs:
            if name.lower() != arr:
                continue
            key = tuple(norm(a) for a in args)
            if not key_ok(key, vs) or not defined(key):
                ok[0] = False

    def push(kind, var=None):
        stack.append({'kind': kind, 'cur': set(), 'br': [], 'else': False, 'dead': False, 'var': var})

    def branch(is_else):
        if len(stack) > 1:
            f = stack[-1]
            f['br'].append((f['cur'], f['dead']))
            f['cur'], f['dead'] = set(), False
            f['else'] = f['else'] or is_else

    def close():
        if len(stack) > 1:
            f = stack.pop()
            live = [c for c, d in f['br'] + [(f['cur'], f['dead'])] if not d]
            if f['kind'] == 'branch' and f['else'] and live:
                stack[-1]['cur'] |= set.intersection(*live)
            elif f['kind'] == 'do' and f['var'] and not f['dead']:
                v, a, b = f['var']
                for key in f['cur']:
                    if v in key:
                        for x in range(a, b + 1):
                            stack[-1]['cur'].add(tuple(str(x) if y == v else y for y in key))
                    else:
                        stack[-1]['cur'].add(key)

    def one(st, cond):
        low = st.lower()
        si = split_if(st)
        if si and si[0] == 'block':
            read(si[1])
            push('branch')
            return
        if si:
            read(si[1])
            one(si[2], True)
            return
        if re.fullmatch(r'(cycle|exit|return)\b.*', low) and not cond:
            stack[-1]['dead'] = True
        elif re.match(r'else\s*if\b', low):
            branch(False)
            read(st[st.index('(') + 1:st.rindex(')')] if '(' in st else '')
        elif re.match(r'else\b', low):
            branch(True)
        elif re.match(r'(end\s*if|end\s*select|enddo|end\s*do)\b', low):
            close()
        elif re.match(r'select\s+case\b', low):
            read(st[st.index('('):])
            push('branch')
            stack[-1]['first'] = True
        elif re.match(r'case\b', low):
            if stack[-1].pop('first', False):
                stack[-1]['cur'], stack[-1]['dead'] = set(), False
                stack[-1]['else'] = bool(re.match(r'case\s+default\b', low))
            else:
                branch(bool(re.match(r'case\s+default\b', low)))
        elif re.match(r'do\b', low):
            h = header(st)
            if h and h[0] == 'serial':
                read(h[2])
                m = re.match(r'do\s+(\w+)\s*=\s*(.*)$', st, re.I)
                parts = [x.strip() for x in split_args(m.group(2))]
                var = None
                if len(parts) == 2 and all(re.fullmatch(r'[+-]?\d+', x) for x in parts) and \
                        int(parts[0]) <= int(parts[1]):
                    var = (m.group(1).lower(), int(parts[0]), int(parts[1]))
                push('do', var)
            elif h and h[0] == 'concurrent':
                p = st.index('(')
                d, q = 1, p + 1
                while q < len(st) and d:
                    d += {'(': 1, ')': -1}.get(st[q], 0)
                    q += 1
                specs = [x for x in split_args(st[p + 1:q - 1]) if '=' in x]
                read(' '.join(x.split('=', 1)[1] for x in specs))
                var = None
                if len(specs) == 1 and len(split_args(st[p + 1:q - 1])) == 1:
                    n0, rng = specs[0].split('=', 1)
                    lo_hi = [x.strip() for x in rng.split(':')]
                    if len(lo_hi) == 2 and all(re.fullmatch(r'[+-]?\d+', x) for x in lo_hi) and \
                            int(lo_hi[0]) <= int(lo_hi[1]):
                        var = (n0.strip().lower(), int(lo_hi[0]), int(lo_hi[1]))
                push('do', var)
            else:
                read(st[2:])
                push('do')
        elif re.match(r'call\b', low):
            if re.search(r'(?<![%\w])' + re.escape(arr) + r'\b', low):
                ok[0] = False
        else:
            m = re.match(ASSIGN, st)
            if m and not m.group(1) and not re.match(r'(if|else|elseif|end|endif|cycle)\b', m.group(2).lower()):
                read(m.group(5) + ' ' + (m.group(4) or ''))
                if m.group(2).lower() == arr:
                    if m.group(4) is None:
                        ok[0] = False
                    else:
                        key = tuple(norm(a) for a in split_args(m.group(4)))
                        if key_ok(key, cvars()) and not cond:
                            stack[-1]['cur'].add(key)
            else:
                read(st)

    for _, st in stmts:
        one(st, False)
    return ok[0]


def scratch_reads(sts, cand):
    """{array: [(statement index, innermost enclosing loop span or None)]} for every statement that
    reads a candidate local array (declarations and the subroutine statement excluded)."""
    spans = []
    for t, (_, st) in enumerate(sts):
        if re.match(r'do\b', st, re.I):
            spans.append((t, loop_end(sts, t)))
    out = {a: [] for a in cand}
    for t, (_, st) in enumerate(sts):
        if '::' in st or re.match(r'(.*\s)?(subroutine|function)\s', st, re.I) or \
                re.match(r'end\s+(subroutine|function)\b', st, re.I):
            continue
        m = re.match(ASSIGN, st)
        text = st
        if m and not re.match(r'(if|else|elseif|end|endif|cycle)\b', m.group(2).lower()):
            text = (m.group(1) or '') + ' ' + m.group(5) + ' ' + (m.group(4) or '')
        arrs, bare = refs(text)
        names = {n.lower() for n, _ in arrs} | {x.lower() for x in bare}
        for a in cand:
            if a in names:
                inner = [(s0, e0) for s0, e0 in spans if s0 < t < e0]
                out[a].append((t, max(inner) if inner else None))
    return out


def scratch_for(sts, reads, s0, e0):
    """Candidate arrays that may be `local` to the loop sts[s0..e0]: every read of one outside that
    loop lies in a loop that does not contain it and that reads only what it wrote itself
    (array_covered), so no value written in the loop is read after it, nor one written before it
    inside it (the caller also checks array_covered on the loop's own body)."""
    out = set()
    for a, rs in reads.items():
        good = True
        for t, sp in rs:
            if s0 < t < e0:
                continue
            if sp is None or (sp[0] <= s0 and e0 <= sp[1]) or not array_covered(a, sts[sp[0]:sp[1] + 1]):
                good = False
                break
        if good:
            out.add(a)
    return out


def analyse(nest_vars, body, declared_arrays, tab, scratch=frozenset()):
    lv = [v.lower() for v in nest_vars]
    alias = {}        # scalar -> loop var it is an affine shift of (k = kstart + kk - 1)
    scalars_set, reasons = [], []
    writes, reads = {}, {}
    for st in exits_here(body):
        reasons.append('exit: ' + st[:50])
    for _, st in body:
        low = st.lower()
        if re.search(FORBIDDEN, low):
            reasons.append('forbidden statement: ' + st[:50])
        if re.match(r'(do|enddo|end do)\b', low):
            reasons.append('inner loop: ' + st[:50])
            continue
        si = split_if(st)
        cst = si[2] if si and si[0] == 'oneline' else st
        if re.match(r'call\b', cst, re.I):
            eff = call_effects(cst, tab)
            if eff is None:
                reasons.append('call (not a pure/elemental subroutine of this file): ' + st[:50])
                continue
            text = si[1] if si and si[0] == 'oneline' else ''
            for a, it in eff:
                d = re.fullmatch(DESIGNATOR, a)
                if it != 'out':
                    text += ' ' + a
                elif d.group(2):
                    text += ' ' + d.group(2)
                if it == 'in':
                    continue
                t = d.group(1).lower()
                if '%' in t and not d.group(2):
                    reasons.append('writes a derived-type component shared by all iterations: ' + t)
                elif d.group(2) is not None:
                    writes.setdefault(t, set()).add(tuple(x.strip().lower() for x in split_args(d.group(2))))
                elif t in declared_arrays:
                    reasons.append('whole-array write to %s by %s' % (t, cst[:40]))
                else:
                    if t in lv:
                        reasons.append('assigns a loop index')
                    if t not in scalars_set:
                        scalars_set.append(t)
            arr, _ = refs(text)
            for name, args in arr:
                if name.lower() in declared_arrays or '%' in name:
                    reads.setdefault(name.lower(), set()).add(tuple(x.lower() for x in args))
            for b in refs(text)[1]:
                if b.lower() in declared_arrays and b.lower() in writes:
                    reasons.append('whole-array reference to written %s' % b.lower())
            continue
        m = re.match(ASSIGN, st)
        cond_and_rhs = st
        if m and not re.match(r'(if|else|elseif|end|endif|cycle)\b', m.group(2).lower()):
            tgt, idx, rhs = m.group(2), m.group(4), m.group(5)
            cond_and_rhs = (m.group(1) or '') + ' ' + rhs + ' ' + (idx or '')
            if idx is None and '%' in tgt:
                reasons.append('writes a derived-type component shared by all iterations: ' + tgt)
            elif idx is None:
                t = tgt.lower()
                if t in lv:
                    reasons.append('assigns a loop index')
                if t not in scalars_set:
                    scalars_set.append(t)
                for v in lv:
                    if re.fullmatch(r'\s*\w+\s*\+\s*%s\s*-\s*1\s*' % v, rhs, re.I) or \
                       re.fullmatch(r'\s*%s\s*[+-]\s*\w+\s*' % v, rhs, re.I):
                        alias[t] = v
            else:
                writes.setdefault(tgt.lower(), set()).add(tuple(a.strip().lower() for a in split_args(idx)))
        arr, bare = refs(cond_and_rhs)
        for name, args in arr:
            if name.lower() in declared_arrays or '%' in name:
                reads.setdefault(name.lower(), set()).add(tuple(a.lower() for a in args))
    exempt = [a for a in sorted(scratch) if (a in writes or a in reads) and array_covered(a, body)]
    for a in exempt:
        writes.pop(a, None)
        reads.pop(a, None)
    unassigned = flow_reads(body, tab, declared_arrays)
    carried = [s for s in scalars_set if s in unassigned and s not in alias]
    if carried:
        reasons.append('scalar read before assignment (carried): ' + ', '.join(carried))

    def canon(t):
        return tuple(alias.get(x, x) for x in t)
    reduction = []
    for a, idxs in writes.items():
        for t in idxs:
            ct = canon(t)
            used = {x for x in ct if x in lv}
            if not all(x in lv or x == ':' for x in ct):
                reasons.append('write %s%s not indexed by the loop indices' % (a, t))
            elif used != set(lv):
                missing = [v for v in lv if v not in used]
                if missing == [lv[0]] and len(idxs) == 1 and canon(next(iter(reads.get(a, {t})))) == ct:
                    reduction.append(a)
                else:
                    reasons.append('write %s%s misses loop index %s' % (a, t, ','.join(missing)))
            for r in reads.get(a, ()):
                if canon(r) != ct:
                    reasons.append('%s written at %s but read at %s' % (a, t, r))
    if reasons:
        return 'SEQUENTIAL', reasons, []
    local = [s for s in scalars_set if s not in lv] + exempt
    if reduction:
        return 'REDUCTION', ['accumulates %s over %s' % (', '.join(reduction), lv[0]),
                             'local: ' + (', '.join(local) or '-')], local
    return 'MAP', ['local: ' + (', '.join(local) or '-')], local



def const_count(bounds):
    """True if a serial header's bounds ('a b') are both integer literals: a fixed trip count
    (quadrature points, stencil taps), not a range built from box bounds."""
    p = bounds.split()
    return len(p) == 2 and all(re.fullmatch(r'[+-]?\d+', x) for x in p)


def header(st):
    """('serial', [var], bounds, step) or ('concurrent', [vars], bounds, locals) for a `do`, else None."""
    m = re.match(r'do\s+concurrent\s*\(', st, re.I)
    if m:
        p, d = m.end(), 1
        q = p
        while q < len(st) and d:
            d += {'(': 1, ')': -1}.get(st[q], 0)
            q += 1
        specs = split_args(st[p:q - 1])
        names = [x.split('=')[0].strip().lower() for x in specs]
        bounds = ' '.join(x.split('=', 1)[1] for x in specs if '=' in x)
        return 'concurrent', names, bounds, st[q:]
    m = re.match(r'do\s+(\w+)\s*=\s*(.*)$', st, re.I)
    if m:
        parts = split_args(m.group(2))
        return 'serial', [m.group(1).lower()], ' '.join(parts[:2]), (parts[2].strip() if len(parts) > 2 else None)
    return None


def loop_end(sts, t):
    """Index of the `enddo` closing the loop opened at statement t."""
    depth, b = 0, t
    while b < len(sts):
        low = sts[b][1].lower()
        if re.match(r'do\b', low):
            depth += 1
        elif re.match(r'(enddo|end\s*do)\b', low):
            depth -= 1
            if depth == 0:
                return b
        b += 1
    raise ValueError('unclosed loop at statement %d' % t)


def level(var, step, body, tab, declared, scratch=frozenset(), const_bounds=False):
    """Can the serial loop over `var` become `do concurrent` with `body` (inner loops included)
    unchanged?  Every array the body writes must take `var` as a bare subscript at one fixed
    position in every reference to it, so distinct iterations touch disjoint elements."""
    v = var.lower()
    reasons = []
    if step is not None:
        reasons.append('loop step ' + step)
    if const_bounds:
        reasons.append('constant trip count (not a box range)')
    for st in exits_here(body):
        reasons.append('exit: ' + st[:50])
    scalars_set, scoped, inner = [], set(), []
    written, allrefs, bare_names = set(), [], set()

    def note_scalar(t):
        if t == v:
            reasons.append('assigns the loop index')
        if t not in scalars_set:
            scalars_set.append(t)

    for n, (_, st) in enumerate(body):
        low = st.lower()
        if re.search(FORBIDDEN, low):
            reasons.append('forbidden statement: ' + st[:50])
        if re.match(r'(enddo|end\s*do)\b', low):
            continue
        si = split_if(st)
        cst = si[2] if si and si[0] == 'oneline' else st
        h = header(st)
        text = st
        if re.match(r'call\b', cst, re.I):
            eff = call_effects(cst, tab)
            if eff is None:
                reasons.append('call (not a pure/elemental subroutine of this file): ' + st[:50])
                continue
            text = si[1] if si and si[0] == 'oneline' else ''
            for a, it in eff:
                d = re.fullmatch(DESIGNATOR, a)
                if it != 'out':
                    text += ' ' + a
                elif d.group(2):
                    text += ' ' + d.group(2)
                if it == 'in':
                    continue
                t = d.group(1).lower()
                if '%' in t and not d.group(2):
                    reasons.append('writes a derived-type component shared by all iterations: ' + t)
                elif d.group(2) is not None:
                    written.add(t)
                    allrefs.append((t, tuple(x.strip().lower() for x in split_args(d.group(2)))))
                elif t in declared:
                    written.add(t)
                    bare_names.add(t)
                else:
                    note_scalar(t)
        elif h:
            kind, names, bounds, _ = h
            text = bounds
            if kind == 'concurrent':
                scoped.update(names)      # construct entities of the inner do concurrent
            else:
                for x in names:
                    if x == v:
                        reasons.append('assigns the loop index')
                    else:
                        inner.append((n, x))   # local, unless that inner loop is converted too
        else:
            m = re.match(ASSIGN, st)
            if m and not re.match(r'(if|else|elseif|end|endif|cycle)\b', m.group(2).lower()):
                tgt, idx, rhs = m.group(2), m.group(4), m.group(5)
                text = (m.group(1) or '') + ' ' + rhs + ' ' + (idx or '')
                if idx is None and '%' in tgt:
                    reasons.append('writes a derived-type component shared by all iterations: ' + tgt)
                elif idx is None:
                    note_scalar(tgt.lower())
                else:
                    written.add(tgt.lower())
                    allrefs.append((tgt.lower(), tuple(a.strip().lower() for a in split_args(idx))))
        arr, bare = refs(text)
        for name, args in arr:
            allrefs.append((name.lower(), tuple(a.lower() for a in args)))
        bare_names.update(x.lower() for x in bare)
    unassigned = flow_reads(body, tab, declared)
    carried = [x for x in dict.fromkeys(scalars_set + [x for _, x in inner]) if x in unassigned and x != v]
    if carried:
        reasons.append('scalar read before assignment (carried): ' + ', '.join(carried))
    exempt = [a for a in sorted(scratch) if a in written and array_covered(a, body)]
    pos = {}
    for a, t in allrefs:
        if a not in written or a in exempt:
            continue
        at = [p for p, x in enumerate(t) if x == v]
        other = [p for p, x in enumerate(t) if x != v and re.search(r'\b%s\b' % v, x)]
        if len(at) != 1 or other:
            reasons.append('%s%s does not take %s as one bare subscript' % (a, t, v))
        elif pos.setdefault(a, at[0]) != at[0]:
            reasons.append('%s%s takes %s at another position' % (a, t, v))
    for a in sorted(written & bare_names):
        reasons.append('whole-array reference to written %s' % a)
    return list(dict.fromkeys(reasons)), [x for x in scalars_set if x != v and x not in scoped] + exempt, inner


def h_var(st):
    return header(st)[1][0]


def directive_start(sub, ln):
    """First line of the directive block directly above the loop starting at sub[ln] (blank lines
    skipped, then every consecutive `!$omp`/`!$acc` line, continuations included); ln if none."""
    b = ln - 1
    while b >= 0 and not sub[b].strip():
        b -= 1
    if b < 0 or not re.match(r'\s*!\$(omp|acc)\b', sub[b], re.I):
        return ln
    while b - 1 >= 0 and re.match(r'\s*!\$(omp|acc)\b', sub[b - 1], re.I):
        b -= 1
    return b


def directive(lines, drop_omp):
    """True if a directive in `lines` keeps the loop serial.  drop_omp: 0 keeps every directive,
    1 (--drop-omp) drops CPU OpenMP, 2 (--drop-omp-target) also drops `!$omp target`.  A continuation
    line (after a directive line ending in `&`) belongs to the directive it continues."""
    target = False
    cont = False
    for x in lines:
        if re.match(r'\s*!\$acc\b', x, re.I):
            return True
        if re.match(r'\s*!\$omp\b', x, re.I):
            target = (cont and target) or bool(re.search(r'\btarget\b', x, re.I))
            if not drop_omp or (drop_omp < 2 and target):
                return True
            cont = x.rstrip().endswith('&')
        else:
            cont = False
    return False


def live_after(sts, start, end, names, dummies, tab, declared):
    """Of `names` (scalars assigned in the loop sts[start..end]), those whose value can be read after
    it: after the loop before a definite reassignment, at the top of the next iteration of an
    enclosing loop, or by the caller (dummy arguments)."""
    reads = flow_reads(sts[end + 1:], tab, declared)
    for t0 in range(start):
        if re.match(r'do\b', sts[t0][1], re.I) and loop_end(sts, t0) > end:
            reads += flow_reads(sts[t0 + 1:start], tab, declared)
            break
    return [x for x in names if x in reads or x in dummies]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    drop_omp = 2 if '--drop-omp-target' in sys.argv[1:] else (1 if '--drop-omp' in sys.argv[1:] else 0)
    path, names = args[0], [n.lower() for n in args[1].split(',')]
    L = open(path).read().split('\n')
    tab = pure_table(L)
    i = 0
    while i < len(L):
        m = re.match(r'\s*(?:pure\s+|elemental\s+)*subroutine\s+(\w+)', code(L[i]), re.I)
        if not m or m.group(1).lower() not in names:
            i += 1
            continue
        s = i
        e = next(j for j in range(s, len(L)) if re.match(r'\s*end\s+subroutine\b', code(L[j]), re.I))
        sub = L[s:e + 1]
        declared = set()
        for _, st in statements(sub):
            if '::' in st and ('dimension' in st.lower() or 'pointer' in st.lower() or '(' in st.split('::')[1]):
                rhs = st.split('::', 1)[1]
                if 'dimension' in st.lower().split('::')[0] or 'pointer' in st.lower().split('::')[0]:
                    names_ = [n.split('(')[0].split('=')[0].strip().lower() for n in split_args(rhs)]
                else:
                    names_ = [n.split('(')[0].strip().lower() for n in split_args(rhs) if '(' in n]
                declared.update(names_)
        sts = statements(sub)
        hd = re.match(r'.*?subroutine\s+\w+\s*\((.*)\)', sts[0][1], re.I)
        dummies = {a.strip().lower() for a in split_args(hd.group(1))} if hd else set()
        cand = set()
        for _, st in sts:
            if '::' not in st:
                continue
            attrs = st.split('::')[0].lower()
            if not re.match(r'\s*(real|integer|logical)\b', attrs) or \
                    re.search(r'\b(pointer|target|save|parameter|intent|allocatable)\b', attrs):
                continue
            for n in split_args(st.split('::', 1)[1]):
                nm = n.split('(')[0].split('=')[0].strip().lower()
                if nm and nm not in dummies and ('dimension' in attrs or '(' in n.split('=')[0]):
                    cand.add(nm)
        reads_of = scratch_reads(sts, cand)
        covered, serial_idx = set(), set()
        k = 0
        while k < len(sts):
            ln, st = sts[k]
            if not re.match(r'do\s+\w+\s*=', st, re.I) or re.match(r'do\s+concurrent', st, re.I):
                k += 1
                continue
            nest, j = [], k
            while j < len(sts) and re.match(r'do\s+(\w+)\s*=', sts[j][1], re.I) and \
                    not re.match(r'do\s+concurrent', sts[j][1], re.I):
                nest.append(re.match(r'do\s+(\w+)', sts[j][1], re.I).group(1))
                j += 1
            depth, b = len(nest), j
            while depth:
                t = sts[b][1].lower()
                if re.match(r'do\b', t):
                    depth += 1
                elif re.match(r'(enddo|end do)\b', t):
                    depth -= 1
                b += 1
            body = sts[j:b - len(nest)] if all(re.match(r'(enddo|end do)', sts[x][1], re.I)
                                               for x in range(b - len(nest), b)) else sts[j:b - 1]
            kind, why, local = analyse(nest, body, declared, tab, scratch_for(sts, reads_of, k, b - 1))
            consts = [nest[x] for x in range(len(nest)) if const_count(header(sts[k + x][1])[2])]
            if consts and kind != 'SEQUENTIAL':
                kind, why = 'SEQUENTIAL', ['constant trip count (not a box range): ' + ', '.join(consts)]
            if kind != 'SEQUENTIAL':
                live = live_after(sts, k, b - 1, local, dummies, tab, declared)
                if live:
                    kind, why = 'SEQUENTIAL', ['scalar live after the loop (carried, or a reduction): '
                                               + ', '.join(live)]
            last = sts[b - 1][0]
            span = sub[directive_start(sub, ln):last + 1]
            if directive(span, drop_omp):
                kind, why = 'SEQUENTIAL', ['OpenMP/OpenACC directive on or in the nest: apply the '
                                           "plan's device-directive policy"] + (why if kind == 'SEQUENTIAL' else [])
            print('%-26s line %5d  %-11s do %-18s %s' % (m.group(1), s + ln + 1, kind, ','.join(nest),
                                                        '; '.join(why)))
            if kind != 'SEQUENTIAL':
                covered.update(range(k, b))
            if kind == 'REDUCTION':
                serial_idx.add(k)          # the reduction index stays a serial do, moved inside
            k = j if kind == 'SEQUENTIAL' else b   # inner nests of a sequential loop are analysed too
        verdict = {}
        for t, (ln, st) in enumerate(sts):
            h = header(st)
            if t in covered or not h or h[0] != 'serial':
                continue
            end = loop_end(sts, t)
            why, local, inner = level(h[1][0], h[3], sts[t + 1:end], tab, declared,
                                     scratch_for(sts, reads_of, t, end), const_count(h[2]))
            if not why:
                live = live_after(sts, t, end, local + [x for _, x in inner], dummies, tab, declared)
                if live:
                    why = ['scalar live after the loop (carried, or a reduction): ' + ', '.join(live)]
            if directive(sub[directive_start(sub, ln):sts[end][0] + 1], drop_omp):
                why = ["OpenMP/OpenACC directive on or in the loop: apply the plan's device-directive policy"] + why
            verdict[t] = (end, not why, why, local, [(t + 1 + n, x) for n, x in inner])
        for t, (end, ok, why, local, inner) in sorted(verdict.items()):
            ln = sts[t][0]
            if ok:
                # an inner loop that stays serial (or is a REDUCTION's serial index) defines its index
                # in every iteration: local; one converted to do concurrent scopes its own index
                stays = [x for u, x in inner if (u in verdict and not verdict[u][1]) or u in serial_idx]
                local = list(dict.fromkeys(local + stays))
                inn = verdict.get(t + 1)
                if inn and inn[1] and inn[0] == end - 1:
                    local = [x for x in local if x != h_var(sts[t + 1][1])]
                merge = ''
                if inn and inn[1] and inn[0] == end - 1:
                    merge = '; merges with the level at line %d' % (s + sts[t + 1][0] + 1)
                print('%-26s line %5d  LEVEL-CONCURRENT do %-9s local: %s%s' % (
                    m.group(1), s + ln + 1, h_var(sts[t][1]), ', '.join(local) or '-', merge))
            else:
                print('%-26s line %5d  LEVEL-SERIAL     do %-9s %s' % (m.group(1), s + ln + 1, h_var(sts[t][1]),
                                                                       '; '.join(why)))
        i = e + 1


if __name__ == '__main__':
    main()
