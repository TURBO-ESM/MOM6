---
name: convert_serial_loops_to_do_concurrent
version: "0.4.0"
description: Convert the serial `do` loop nests of MOM6 subroutines to `do concurrent` where a scripted dependency check proves every iteration independent -- pointwise maps become one `do concurrent`, per-point reductions over the outer index are interchanged (`do concurrent` over the points, the reduction serial inside), and in any other nest each loop level whose iterations are independent on their own becomes `do concurrent` where it stands (a column recurrence becomes `do concurrent (j)` / serial `do k` / `do concurrent (i)`) -- leaving anything unproven serial. Loop bodies never change, so results are bit-for-bit. Use before convert_loops_to_box_iterators on code nobody has yet converted, so every computational loop can map onto an AMReX `ParallelFor`.
user-invocable: true
argument-hint: <work-directory> <function-name>[,<function-name>...] [--enable_git_commit] [--disable_git_commit]
---

# Convert serial loop nests to `do concurrent`

`convert_loops_to_box_iterators` rewrites `do concurrent` headers only; a serial `do` nest is out
of its scope, and an AMReX port needs every computational loop as a `ParallelFor`. This skill
converts a serial nest only when a script proves its iterations independent. It changes loop
control statements only: the body, its order and its arithmetic are untouched, so the result is
bit-for-bit on CPU. What CPU testing cannot show is a dependency or a shared temporary that
would race on a GPU or under OpenMP; that is why the proof is a script, not a test.

Campaign decisions recorded in the calling plan (`convert_calltree`) are applied, not re-asked.

## Help message

If the arguments are empty, `help`, `--help` or `-h`, print this and stop:

```
Usage: /convert_serial_loops_to_do_concurrent <work-directory> <function-name>[,<function-name>...] [--enable_git_commit] [--disable_git_commit]

Convert serial do-loop nests whose iterations are provably independent to
do concurrent (maps) or interchange them (per-point reductions). Bodies untouched.
```

## Classification (`check_loop_independence.py` in this directory)

Run `check_loop_independence.py <file> <subroutines>` (add `--drop-omp` when the plan drops CPU
OpenMP, `--drop-omp-target` when it drops offload directives too); it classifies every serial nest (`do` statements directly nested, on one line or
consecutive lines) and is conservative: anything it cannot prove is SEQUENTIAL.

**Scalars.** "Assigned before it is read" is checked per path: an assignment inside a `do` counts
only until its `enddo`, one inside an `if`/`select` branch counts after the construct only if every
branch (including an `else`/`case default`) assigns it, a branch ending in `cycle`/`exit`/`return`
drops out, and one under a one-line `if` never counts after that statement. A scalar also must not
be **live after the loop**: read after it before a definite reassignment, at the top of an
enclosing loop's next iteration, or a dummy argument. A running maximum, an OR flag (`do_any`)
or a scalar sum is carried or a reduction, never `local`.

**Scratch arrays.** A local array (explicit shape; not a dummy, pointer, target, `save`,
`parameter` or allocatable) used as per-iteration scratch, such as `intz(5)` in the Boole's-rule
integrals, is `local` to a loop and exempt from the indexing rules when every element read in an
iteration was written earlier in that iteration on every path (constant subscripts, or the index of
an inner serial loop with constant bounds `a <= b`, which covers `a..b` after its `enddo`), and every
read of it outside the loop lies in another loop, not containing this one, that likewise reads only
what it wrote itself. Any other subscript, a whole-array reference or a call actual disqualifies it.
It goes in `DO_LOCALITY(local(...))` with the scalars.

**Constant trip counts.** A loop whose bounds are both integer literals (`do m=2,4` over quadrature
points, `do n=1,5`) is never converted, alone or as a level of a nest: it is not a box range for
`convert_loops_to_box_iterators`, and inside a converted loop it runs serially in each iteration
anyway. Its index goes in the enclosing converted loop's `local` list, as for any inner serial loop.

**Calls and `exit`.** A call to a `pure`/`elemental` subroutine of the same file is analysed
through its dummies' intents: `in` actuals are reads, `out` actuals writes, `inout` both (an
undeclared intent counts as `inout`); a whole-array actual written is a whole-array write. Any
other call is SEQUENTIAL. An `exit` counts only against the loop it leaves (one in an inner loop
does not block the levels around it).

| Class | Condition (all must hold) | Conversion |
|---|---|---|
| **MAP** | every array written is indexed by exactly the loop indices (or a scalar that is an index shift, `k = kstart + kk - 1`), with `:` allowed for whole dimensions; an array that is written is read only at the written point; every scalar assigned in the body is assigned before it is read and is not live after the loop (**Scalars**); no `exit`, `return`, `goto`, I/O, or `call` other than to a `pure`/`elemental` subroutine of the file (**Calls**) | one `do concurrent` over the nest's indices, in the original nest order; the assigned scalars go in `DO_LOCALITY(local(...))` |
| **REDUCTION** | as MAP, except some targets omit the **outermost** index and are only accumulated (`X(i,j) = X(i,j) + …`) | interchange: `do concurrent` over the inner indices, the outer index as a serial `do` inside. Each point still accumulates in the original order, so the sum is bit-for-bit. |
| **SEQUENTIAL** | anything else (carried or live-out scalars, shifted reads of a written array, inner loops, calls, a write to a scalar derived-type component, an `!$acc` or `!$omp` directive on or in the nest, unless `--drop-omp` and not `!$omp target`, or `--drop-omp-target` and not `!$acc`) | none as a whole; inner nests of a sequential loop are classified on their own (e.g. a smoothing pass loop stays serial, its sweeps convert), then its levels (below) |

**Levels.** Every serial `do` left outside a MAP or REDUCTION nest (each level of a SEQUENTIAL
nest, perfectly nested or not) is then classified on its own, over its whole body, inner loops
included:

| Verdict | Condition (all must hold) | Conversion |
|---|---|---|
| **LEVEL-CONCURRENT** | every array the body writes takes this loop's index as one bare subscript, at the same position in every reference to it (its other subscripts may be a constant, an enclosing loop's index, or anything else free of this index); every scalar assigned, and every inner serial loop's index, is assigned before it is read and is not live after the loop; no `exit` leaving this loop, no `return`, `goto`, I/O, `call` other than to a `pure`/`elemental` subroutine of the file, directive (as for SEQUENTIAL) or loop step | this `do` alone becomes `do concurrent`, its body unchanged; one whose whole body is another LEVEL-CONCURRENT loop merges with it into one header (the checker names the merge) |
| **LEVEL-SERIAL** | anything else | none |

Distinct iterations then touch disjoint elements of every written array, and each runs its own
statements in their original order, so the result is bit-for-bit. A column recurrence
(`do j ; do k ; do i ; p(i,j,K+1) = p(i,j,K) + …`) becomes `do concurrent (j)` / serial `do k` /
`do concurrent (i)`, as upstream already writes it in `Set_pbce_Bouss`. The nest order never
changes: no loop is interchanged or fused.

Raw-array code works the same: derived-type designators (`CS%Kh_bg_xy(I,J)`, `G%IdxCu(I,j)`) are
treated as arrays, and a nest carrying a device directive is treated as the plan's recorded
device-directive policy says (converting it changes what runs on the device and what data must be
there); with no recorded policy it stays serial and is a question for the user.
- **CPU OpenMP dropped** (`--drop-omp`): a converted nest's `!$OMP parallel do` directive and its
  `!$OMP` continuation lines (and a matching `!$OMP end parallel do`) are deleted with it.
- **Offload dropped too** (`--drop-omp-target`, e.g. "GPU comes through AMReX"): in the same commit,
  delete the data-only directives (`target enter/exit data`, `target update`,
  `target data … end target data`, `declare target`) with their continuation lines, and replace
  each offloaded loop's directive (`target teams loop`, `target` + `parallel loop`) by the
  `do concurrent` the checker proves. Cross-check its `private(...)` list against the checker's
  `local` list (an inner loop converted to `do concurrent` scopes its own index); a difference is a
  question for the user. Never leave an offloaded loop plain serial in a commit.
- `!$acc` always keeps a nest serial.

`cycle` is allowed in `do concurrent`; `exit` is not. Distinct array names are assumed not to
alias; that holds for `%view` pointers of distinct containers and must be confirmed otherwise.
**Show the table before editing.** A nest the plan expects converted that comes out SEQUENTIAL is
a question for the user, never forced.

## Steps

### 0. Validate inputs

As `convert_array_containers` Step 0 items 1–4; invoke `array_container_lessons` if not loaded.
The file must already include `do_concurrent_compat.h` (for `DO_LOCALITY`) if any converted nest
needs a `local` list; otherwise add the `#include` beside the module's other includes.

### 1. Classify and show

Run the checker on every target; table subroutine, line, nest, class, `local` list or reasons.

### 2. Rewrite the loop control only

- **MAP:** the `do` statements become one header,
  `do concurrent (kk=1:kmax, j=js:je, i=is:ie) DO_LOCALITY(local(k))` (bounds `a,b` → `a:b`,
  index names, case and order unchanged), and the matching `enddo`s become one `enddo`. Text that
  shared a line with the loop statements (`… ; if (mask(i,j) > 0.0) then`, `endif ; enddo ;
  enddo`) keeps its statements; only line breaks around it may change. Never put a statement
  after `DO_LOCALITY(...)` on the same line: the macro expands to `;` on compilers without
  locality support.
- **REDUCTION:** `do concurrent` over the inner indices (with the `local` list), then the outer
  `do` (unchanged) inside it, the body, its `enddo`, and the outer `enddo`.
- **LEVEL-CONCURRENT:** that `do` statement alone becomes `do concurrent (x=a:b)`, in place; its
  `enddo` stays. A merge named by the checker is written as for MAP. The `local` list holds the
  scalars assigned in the body and the index of every inner loop that stays a serial `do` (each
  `do` defines its index in every iteration; precedent `MOM_density_integrals.F90`,
  `local(intz, pos, ii, jj, m)`); an inner loop converted too keeps its index to itself.
- A loop stride (`do s=1,0,-1`) or a non-unit step is never converted.

### 3. Verify, by script

- **Bodies:** with loop-control statements removed, every subroutine's statement sequence is
  identical to before (canonicalised for `;`/line breaks).
- **Re-check:** on the edited code the checker reports no MAP or REDUCTION nest and no
  LEVEL-CONCURRENT loop; its LEVEL-SERIAL set is the original one plus the serial inner loop of
  each REDUCTION (serial by design).
- **Locality:** every scalar assigned inside a converted loop, and the index of every serial loop
  inside it, is in its `local` list.
- **Format:** line limit (lessons §7); `#if` depth balanced.
- **Build:** don't compile, build or run tests unless the user explicitly allows it in this
  conversation. Say it is unrun; suggest bit-for-bit runs reaching each converted nest. CI does
  not cover GPU offload: say so. Concurrency itself can be exercised on CPU (e.g. nvfortran
  `-stdpar=multicore`, gfortran `-ftree-parallelize-loops=N`): run-to-run differences there point
  at a missed dependency or `local`.

## Invariants (hard rules)

- Only loop-control statements change (and, under `--drop-omp`/`--drop-omp-target`, the OpenMP
  directives the plan's policy drops); bodies, their order and arithmetic never do.
- No loop converted without the checker's MAP, REDUCTION or LEVEL-CONCURRENT verdict; no
  LEVEL-SERIAL loop forced.
- Every scalar assigned in a converted loop is `local`.
- No conversion comment added; never claim an unrun build passed.
- Exactly one `!!SKILLS: 0.4.0` marker per touched file, after the license header.

## Commit (gated)

As `convert_array_containers` Step 8, on branch
`claude_<lowercased first function-name>_do_concurrent`.

## Output to the user

The Step 1 table; per subroutine, nests converted (MAP/REDUCTION) and left (with reasons);
Step 3 results; build status; committed, or the files to commit; `convert_loops_to_box_iterators`
as the next step.
