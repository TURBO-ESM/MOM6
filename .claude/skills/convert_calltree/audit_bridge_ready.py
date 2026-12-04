#!/usr/bin/env python3
"""Bridge-readiness audit for a convert_calltree campaign (Phase 2 exit test, SKILL.md Step 6b).

Usage: audit_bridge_ready.py <file.F90> --targets a,b,... [--primitives c,d,...] [--forbid e,f,...]

  --targets     the Phase 3 bridge targets in the file
  --primitives  the per-point kernels the targets call (Step 2)
  --forbid      extra calls that must not appear in a target's body, e.g. calls into other
                modules that the plan routes through Fortran helpers (horizontal_viscosity:
                calc_QG_slopes,calc_QG_Leith_viscosity,thickness_to_dz,barotropic_get_tav,
                thickness_diffuse_get_KH,ZB2020_copy_gradient_and_thickness,ZB2020_lateral_stress)

Example (vertvisc_family):
  audit_bridge_ready.py src/parameterizations/vertical/MOM_vert_friction.F90 \
      --targets vertvisc_TR,vertvisc_coef_TR,vertvisc_remnant_TR,vertvisc_limit_vel \
      --primitives find_coupling_coef_k,find_coupling_coef,find_coupling_coef_gl90

Checks, per Phase 3 target:
  1. every dummy can cross bind(C) (container/box, non-pointer scalar, grid_core_type/grid_OBC_type,
     a derived type with a bind(C) mirror, a converter AND a record_* capture helper, all three
     covering every field of the type, the OBC pointer, or one opaque host-context
     `type(c_ptr) :: host` dummy that reaches Fortran-only helpers).  The three are looked up in
     the module that defines the type: the file itself, or, for a type the file imports with `use`,
     the imported module's source (found under the repository's src/ and config_src/), or, for a
     type defined in either, in its
     companion module <module>_containers when the type's own module is kept unchanged (e.g.
     MOM_EOS -> MOM_EOS_containers), where all three must also be public.  A polymorphic component (`class(X), allocatable :: f`, e.g.
     EOS_type's `type`) can't be mirrored: it is left out of the field comparison, and the mirror
     may then hold extra fields carrying its data (EOS_C's form constants), which the converter
     must set.  A derived-type pointer dummy is also accepted when the body uses it only as a
     whole actual argument of calls to routines that are not bridge targets or primitives: a
     Fortran-only call left in place (deferred), which the C++ aborts on when its option is set,
     so the pointer crosses as an opaque c_ptr like OBC (PressureForce's SAL_CSp -> calc_SAL);
  2. no Fortran-only work in the body (diagnostics, halo passes incl. pass_var/pass_vector,
     except hchksum/uvchksum under a `debug` condition, accepted as debug-only (PressureForce 1e),
     checksums, reporting, any --forbid call, %alloc/%free/%rebound of a dummy or a component of one
     (local scratch containers are allowed),
     MOM_error, I/O, G%/GV%/US% references, SZ*_ macros, container %alloc/%free);
  3. every do concurrent iterates over a Box_t, except (a) a loop clipped by OBC segment data (`OBC%`
     in its header, or a bound variable assigned from an `OBC%` expression in the target): it runs
     only with OBC active, which the C++ aborts on; (b) a whole-array fill: its only statement sets
     an array, indexed by exactly the header's indices, to a literal constant, and every range is a
     container's data bounds (`X%lb(d):X%ub(d)`) or a vertical `1:n` (`setVal` in C++);
and, for the per-column primitives:
  4. no tv/VarMix/G/GV/US dummies (OBC pointer allowed);
  5. Box_t dummies lead the argument list (user convention; array_container_lessons §7).
Prints PASS/FAIL per item and exits non-zero if anything fails.
"""
import os
import re
import sys
import argparse

ap = argparse.ArgumentParser()
ap.add_argument('file')
ap.add_argument('--targets', required=True)
ap.add_argument('--primitives', default='')
ap.add_argument('--forbid', default='')
opts = ap.parse_args()
src = open(opts.file).read()
TARGETS = [t for t in opts.targets.split(',') if t]
PRIMITIVES = [p for p in opts.primitives.split(',') if p]


def groups(text):
    """bind(C) mirrors, converters and record_* capture helpers defined in one module's source."""
    mirrors = {m.lower() for m in re.findall(r'^type\s*,\s*bind\(C\)(?:\s*,\s*public)?\s*::\s*(\w+)', text,
                                             re.M | re.I)}
    converters = {}
    for m in re.finditer(r'^function (\w+_to_c)\((\w+)\) result\(\w+\)\n((?:.*\n){1,3})', text, re.M):
        t = re.search(r'type\((\w+)\)', m.group(3))
        if t: converters[t.group(1).lower()] = m.group(1)
    recorders = {}
    for m in re.finditer(r'^subroutine (record_\w+)\((.*?)\)\s*$(.*?)^end subroutine \1', text, re.M | re.S):
        args = [a.strip().lower() for a in m.group(2).split(',')]
        for d in re.finditer(r'type\((\w+)\)[^:\n]*::\s*(\w+)', m.group(3)):
            if d.group(2).lower() in args[1:]:
                recorders.setdefault(d.group(1).lower(), (m.group(1), d.group(2), m.group(3)))
    return mirrors, converters, recorders


mirrors, converters, recorders = groups(src)


def type_fields(tn, text=src):
    """Component names of derived type tn, lowercased, with a container's `_a` suffix dropped.
    Polymorphic (`class(...)`) components are left out; see has_polymorphic."""
    m = re.search(r'^type\b[^\n]*::\s*' + tn + r'\b.*?^end type', text, re.M | re.S | re.I)
    if not m: return None
    out, cur = [], ''
    for l in m.group(0).split('\n')[1:-1]:
        l = re.sub(r'!.*', '', l).rstrip()
        if l.endswith('&'):                  # join continued declarations (`real :: &` / `a, &`)
            cur += l[:-1] + ' '
            continue
        l, cur = cur + l.lstrip().lstrip('&'), ''
        if '::' in l and not re.match(r'\s*(procedure|class\s*\()', l, re.I):
            names = l.split('::', 1)[1]
            while re.search(r'\([^()]*\)', names):   # drop array specs, e.g. struct(MAX_CONSTITUENTS)
                names = re.sub(r'\([^()]*\)', '', names)
            out += [re.sub(r'_a$', '', v.split('=')[0].strip().lower()) for v in names.split(',') if v.strip()]
    return set(out)


def has_polymorphic(tn, text=src):
    """Whether derived type tn has a polymorphic (`class(...)`) component."""
    m = re.search(r'^type\b[^\n]*::\s*' + tn + r'\b.*?^end type', text, re.M | re.S | re.I)
    return bool(m and re.search(r'^\s*class\s*\(', m.group(0), re.M | re.I))


def group_gaps(tn, mc, text=src, grp=None, mtext=None):
    """Fields of tn missing from its mirror, converter or capture helper.  text holds tn; mtext,
    when given, is the companion module holding the mirror, converter and capture helper."""
    _, conv_of, rec_of = grp or (mirrors, converters, recorders)
    gaps = []
    tf = type_fields(tn, text)
    if mtext is None: mtext = text
    mf = type_fields(mc, mtext)
    if has_polymorphic(tn, text):
        # the mirror stands in for the polymorphic component with extra fields of its own
        if tf - mf: gaps.append('mirror misses %s' % sorted(tf - mf))
    elif tf != mf: gaps.append('mirror fields differ: %s' % sorted(tf ^ mf))
    conv = re.search(r'^function ' + conv_of[tn] + r'\(.*?^end function', mtext, re.M | re.S).group(0)
    set_ = {re.sub(r'_a$', '', f.lower()) for f in re.findall(r'cdesc%(\w+)\s*=', conv)}
    if mf - set_: gaps.append('converter misses %s' % sorted(mf - set_))
    name, arg, body = rec_of[tn]
    seen = {re.sub(r'_a$', '', f.lower()) for f in re.findall(arg + r'%(\w+)', body, re.I)}
    if tf - seen: gaps.append('%s misses %s' % (name, sorted(tf - seen)))
    return gaps


_module_index = None


def module_source(name):
    """Source text of Fortran module `name`, searched under the repository's src/ and config_src/."""
    global _module_index
    if _module_index is None:
        _module_index = {}
        root = d = os.path.dirname(os.path.abspath(opts.file))
        while os.path.dirname(d) != d:
            if os.path.isdir(os.path.join(d, 'src')) and os.path.isdir(os.path.join(d, 'config_src')):
                root = d
                break
            d = os.path.dirname(d)
        for top in ('src', 'config_src'):
            for dirpath, _, files in sorted(os.walk(os.path.join(root, top))):
                for fn in sorted(files):
                    if not fn.endswith(('.F90', '.f90')): continue
                    path = os.path.join(dirpath, fn)
                    text = open(path, errors='replace').read()
                    for mod in re.findall(r'^\s*module\s+(\w+)\s*$', text, re.M | re.I):
                        _module_index.setdefault(mod.lower(), path)
    path = _module_index.get(name.lower())
    return open(path, errors='replace').read() if path else None


def type_home(tn):
    """(module name, its source, the type's name there) for a type this file imports with `use`."""
    for st in stmts(src):
        m = re.match(r'\s*use\s+(\w+)\s*(?:,\s*only\s*:(.*))?$', st, re.I)
        if not m: continue
        remote = tn
        if m.group(2) is not None:
            names = {}
            for item in m.group(2).split(','):
                local, _, rem = item.partition('=>')
                names[local.strip().lower()] = (rem or local).strip().lower()
            if tn not in names: continue
            remote = names[tn]
        text = module_source(m.group(1))
        if text and type_fields(remote, text) is not None:
            return m.group(1), text, remote
    return None


def is_public(name, text):
    """Whether `name` is accessible from a module that uses the one whose source is text."""
    if not re.search(r'^\s*(implicit none\s*;\s*)?private\s*$', text, re.M | re.I): return True
    return bool(re.search(r'^\s*public\b[^\n]*\b' + name + r'\b', text, re.M | re.I) or
                re.search(r'^type\s*,[^\n]*\bpublic\b[^\n]*::\s*' + name + r'\b', text, re.M | re.I))


def sub(name):
    m = re.search(r'^(?:(?:pure|elemental|impure|recursive) +)*'
                  r'(?:subroutine|(?:(?:real|integer|logical|type\s*\(\s*\w+\s*\))(?:\s*\([^)]*\))? +)?function) +'
                  + name + r'\s*\(.*?^end +(?:subroutine|function) +' + name + r'\s*$', src, re.M | re.S | re.I)
    return m.group(0) if m else None


def stmts(t):
    L = t.split('\n'); out = []; i = 0
    while i < len(L):
        st = L[i] if L[i].lstrip().startswith('!$') else re.sub(r'!.*', '', L[i]); j = i
        while st.rstrip().endswith('&'):
            j += 1; st = st.rstrip()[:-1] + ' ' + re.sub(r'!.*', '', L[j]).strip().lstrip('&')
        out.append(st); i = j + 1
    return out


def dummy_types(t):
    st = stmts(t)
    names = [a.strip() for a in re.search(r'\((.*?)\)', st[0]).group(1).split(',') if a.strip()]
    decl = {}
    for x in st[1:]:
        if '::' in x and not x.lstrip().startswith('!'):
            typ = re.sub(r'\s+', ' ', x.split('::')[0].strip())
            b = x.split('::', 1)[1]
            while re.search(r'\([^()]*\)', b): b = re.sub(r'\([^()]*\)', '', b)
            for v in b.split(','):
                decl.setdefault(v.split('=')[0].strip().lower(), typ)
    return [(n, decl.get(n.lower(), '?')) for n in names]


def mirror_of(tn, mset=None):
    tn = tn.lower()
    cands = {tn + '_c', tn.replace('_type', '_c'), tn.replace('_cs', '_c')} - {tn}  # never its own mirror
    return next((c for c in cands if c in (mirrors if mset is None else mset)), None)


def foreign_group(tn):
    """classify() for a derived type defined in a module this file uses, not in the file itself."""
    home = type_home(tn)
    if home is None: return False, 'no bind(C) mirror for %s' % tn
    mod, text, rtn = home
    return group_check(mod, text, rtn)


def group_check(mod, text, rtn):
    """Mirror, converter and capture helper of type rtn, defined in module mod (source text): looked
    up in text, then in the companion module <mod>_containers."""
    grp = groups(text)
    mset, conv_of, rec_of = grp
    mc = mirror_of(rtn, mset)
    mtext = text
    if not mc:
        # a type kept unchanged in its own module may have its mirror, converter and capture
        # helper in a companion module <module>_containers (e.g. MOM_EOS -> MOM_EOS_containers)
        ctext = module_source(mod + '_containers')
        if ctext:
            grp = groups(ctext)
            mset, conv_of, rec_of = grp
            mc = mirror_of(rtn, mset)
            if mc: mod, mtext = mod + '_containers', ctext
    if not mc: return False, 'no bind(C) mirror for %s' % rtn
    if rtn not in conv_of: return False, 'mirror %s but no converter (module %s)' % (mc, mod)
    if rtn not in rec_of: return False, 'mirror %s + %s but no record_* capture helper (module %s)' % (
        mc, conv_of[rtn], mod)
    gaps = group_gaps(rtn, mc, text, grp, mtext)
    hidden = [n for n in (mc, conv_of[rtn], rec_of[rtn][0]) if not is_public(n, mtext)]
    if hidden: gaps.append('not public in %s: %s' % (mod, ', '.join(hidden)))
    if gaps: return False, '; '.join(gaps)
    return True, 'mirror %s + %s + %s (module %s)' % (mc, conv_of[rtn], rec_of[rtn][0], mod)


def top_args(a):
    """Split an argument list at its top-level commas."""
    out, d, cur = [], 0, ''
    for ch in a:
        if ch == '(': d += 1
        elif ch == ')': d -= 1
        if ch == ',' and d == 0:
            out.append(cur); cur = ''
        else:
            cur += ch
    return out + [cur]


def deferred_only(name, typ, s):
    """True if pointer dummy `name` appears in the body only as a whole actual argument of calls
    to routines that are neither bridge targets nor primitives (deferred Fortran-only calls)."""
    tl = typ.lower()
    if not (re.match(r'type\(\w+\)', tl) and 'pointer' in tl and 'optional' not in tl): return False
    n, uses = name.lower(), 0
    inside = {x.lower() for x in TARGETS + PRIMITIVES}
    for st in stmts(s)[1:]:
        if st.lstrip().startswith('!$') or '::' in st: continue
        if not re.search(r'(?<![%\w])' + n + r'\b', st, re.I): continue
        m = re.match(r'\s*(?:if\s*\(.*\)\s*)?call\s+(\w+)\s*\((.*)\)\s*$', st, re.I)
        if not m or m.group(1).lower() in inside: return False
        args = [x.split('=')[-1].strip().lower() for x in top_args(m.group(2))]
        rest = re.sub(r'(?<![%\w])' + n + r'\b', '', ','.join(
            x for x in top_args(m.group(2)) if x.split('=')[-1].strip().lower() != n), flags=re.I)
        if n not in args or re.search(r'(?<![%\w])' + n + r'\b', rest, re.I): return False
        uses += 1
    return uses > 0


def classify(name, typ):
    tl = typ.lower()
    m = re.match(r'type\((\w+)\)', tl)
    if 'optional' in tl and not (m and m.group(1) == 'ocean_obc_type'):
        return False, 'optional dummy'
    if m:
        tn = m.group(1)
        if tn in ('realarray_t', 'intarray_t', 'logicalarray_t', 'box_t'): return True, 'container/box'
        if tn in ('grid_core_type', 'grid_obc_type'): return True, 'persistent grid group, %C mirror'
        if tn == 'ocean_obc_type' and 'pointer' in tl: return True, 'OBC -> c_ptr'
        if tn == 'c_ptr' and name.lower() == 'host': return True, 'host context -> c_ptr'
        if type_fields(tn) is None and not mirror_of(tn): return foreign_group(tn)
        own = re.search(r'^\s*module\s+(\w+)\s*$', src, re.M | re.I)
        if not mirror_of(tn) and own:
            # defined in this file and kept unchanged: the mirror may be in <module>_containers
            return group_check(own.group(1), src, tn)
        mc = mirror_of(tn)
        if mc and tn in converters and tn in recorders:
            gaps = group_gaps(tn, mc)
            if gaps: return False, '; '.join(gaps)
            return True, 'mirror %s + %s + %s' % (mc, converters[tn], recorders[tn][0])
        if mc and tn not in converters: return False, 'mirror %s but no converter' % mc
        if mc: return False, 'mirror %s + %s but no record_* capture helper' % (mc, converters[tn])
        return False, 'no bind(C) mirror for %s' % tn
    if re.match(r'(real|integer|logical)\b', tl):
        if 'dimension' in tl or 'pointer' in tl: return False, 'raw array/pointer'
        return True, 'scalar'
    if tl.startswith('character'): return False, 'character'
    return False, 'unrecognized type'


EXTRA = [re.escape(x.strip()) for x in opts.forbid.split(',') if x.strip()]
FORBIDDEN = (r'\b(post_data|post_product\w*|query_averaging_enabled|create_group_pass|do_group_pass|'
             r'pass_var|pass_vector|'
             r'\w*chksum|write_[uv]_accel|MOM_error|MOM_read_data|open|write' +
             ''.join('|' + x for x in EXTRA) + r')\s*\(')

ok_all = True
print('%-22s %-6s %-6s %-6s  details' % ('target', 'args', 'body', 'loops'))
for t in TARGETS:
    s = sub(t)
    if s is None:
        print('%-22s MISSING' % t); ok_all = False; continue
    bad_args = [(n, why) for n, typ in dummy_types(s) for ok, why in [classify(n, typ)]
                if not ok and not deferred_only(n, typ, s)]
    dts = dummy_types(s)
    box_pos = [k for k, (n, typ) in enumerate(dts) if re.match(r'type\s*\(\s*box_t\s*\)', typ, re.I)]
    if box_pos != list(range(len(box_pos))):
        bad_args.append((','.join(dts[k][0] for k in box_pos),
                         'Box_t dummies not leading (at %s)' % ','.join(str(k + 1) for k in box_pos)))
    # hchksum/uvchksum under a `debug` condition are accepted debug-only calls (PressureForce Step 1e,
    # user 2026-11-25): the C++ omits them until it has a checksum of its own.
    kept, conds = [], []
    for l in stmts(s)[1:]:
        for st in [x.strip() for x in l.split(';')]:
            low = st.lower()
            m = re.match(r'if\s*\((.*)\)\s*then$', low)
            if m: conds.append(m.group(1))
            elif re.match(r'end\s*if\b', low) and conds: conds.pop()
            one = re.match(r'if\s*\((.*?)\)\s*call\s+(hchksum|uvchksum)\b', low)
            if (re.match(r'call\s+(hchksum|uvchksum)\b', low) and any(re.search(r'\bdebug\b', c) for c in conds)) \
                    or (one and re.search(r'\bdebug\b', one.group(1))):
                continue
            kept.append(st)
    body = '\n'.join(kept)
    code = '\n'.join(l for l in body.split('\n') if not l.lstrip().startswith('!$'))
    bad_body = sorted(set(re.findall(FORBIDDEN, code)))
    bad_body += sorted(set('%s%%' % x for x in re.findall(r'(?<![%\w])(G|GV|US)%\w+', code)))
    bad_body += sorted(set(re.findall(r'SZ[IJK]B?_\(\w+\)', code)))
    # %alloc/%free/%rebound are Fortran-only, but only matter on data that crosses the bridge or
    # persists: a dummy or a component of one.  Local scratch inside the Fortran implementation is
    # allowed (the C++ side manages its own; CorAdCalc_TR precedent).
    dummy_names = {n.lower() for n, _ in dummy_types(s)}
    for base, op in re.findall(r'(?<![%\w])(\w+)(?:%\w+)*%(alloc|free|rebound)\s*\(', code):
        if base.lower() in dummy_names:
            bad_body.append('%s%%...%%%s()' % (base, op))
    bad_body = sorted(set(bad_body))
    heads = re.findall(r'do\s+concurrent\s*\(([^\n]*)', code, re.I)
    # Scalars assigned from OBC segment data: a loop bounded by them is OBC-clipped like `OBC%` itself.
    obc_vars = {v.lower() for v in re.findall(r'(?<![%\w])(\w+)\s*=(?!=)[^;\n]*OBC%', code)}
    clines = [l.strip() for x in code.split('\n') for l in x.split(';') if l.strip()]

    def is_fill(h, k):
        # whole-array fill: the header at clines[k], one `X(idx) = constant` statement, enddo
        if k + 2 >= len(clines) or not re.match(r'end\s*do\b', clines[k + 2], re.I):
            return False
        specs = [r.strip() for r in re.split(r',(?![^()]*\))', header_specs(h)) if r.strip()]
        idx = [r.split('=')[0].strip().lower() for r in specs]
        if not all(re.fullmatch(r'\w+\s*=\s*(\w+%lb\(\d\):\w+%ub\(\d\)|1:\w+)', r) for r in specs):
            return False
        m = re.fullmatch(r'\w+\s*\(([^()]*)\)\s*=\s*[-+]?(\d+\.?\d*([ed][-+]?\d+)?(_\w+)?|\.(true|false)\.)',
                         clines[k + 1], re.I)
        return bool(m) and sorted(a.strip().lower() for a in m.group(1).split(',')) == sorted(idx)

    def obc_clipped(h):
        bounds = ' '.join(r.split('=', 1)[1] for r in re.split(r',(?![^()]*\))', header_specs(h)) if '=' in r)
        return 'OBC%' in h or bool(set(re.findall(r'\w+', bounds.lower())) & obc_vars)
    # A loop clipped by OBC segment bounds runs only with OBC active, which the C++ aborts on.
    def header_specs(h):
        # h starts just after `do concurrent (`: keep up to its balanced `)`, dropping whatever
        # follows on the line (DO_LOCALITY, or `; stmt ; enddo` of a one-line loop)
        d, q = 1, 0
        while q < len(h) and d:
            d += {'(': 1, ')': -1}.get(h[q], 0)
            q += 1
        return h[:q - 1]
    loops = [(l[re.match(r'do\s+concurrent\s*\(', l, re.I).end():], n) for n, l in enumerate(clines)
             if re.match(r'do\s+concurrent\s*\(', l, re.I)]
    assert len(loops) == len(heads), (t, len(loops), len(heads))
    bad_loops = [h[:60] for h, n in loops if not obc_clipped(h) and not is_fill(h, n)
                 if not all(re.match(r'\s*\w+\s*=\s*\w+%idxS\(\d\):\w+%idxE\(\d\)\s*$', r)
                            for r in re.split(r',(?![^()]*\))', header_specs(h))
                            if '=' in r and ':' in r)]
    a, b, c = not bad_args, not bad_body, not bad_loops
    ok_all &= a and b and c
    print('%-22s %-6s %-6s %-6s' % (t, 'PASS' if a else 'FAIL', 'PASS' if b else 'FAIL',
                                    'PASS' if c else 'FAIL'))
    for n, why in bad_args: print('    arg  %-15s %s' % (n, why))
    for x in bad_body: print('    body %s' % x)
    for x in bad_loops: print('    loop %s' % x)

print()
for p in PRIMITIVES:
    s = sub(p)
    if s is None:
        print('%-24s MISSING' % p); ok_all = False; continue
    bad = [(n, typ) for n, typ in dummy_types(s)
           if re.search(r'type\((thermo_var_ptrs|varmix_cs|ocean_grid_type|verticalgrid_type|'
                        r'unit_scale_type)\)', typ.lower())]
    ok_all &= not bad
    print('%-24s %s %s' % (p, 'PASS' if not bad else 'FAIL', ' '.join('%s:%s' % x for x in bad)))

print('\nBRIDGE-READY' if ok_all else '\nNOT BRIDGE-READY')
sys.exit(0 if ok_all else 1)
