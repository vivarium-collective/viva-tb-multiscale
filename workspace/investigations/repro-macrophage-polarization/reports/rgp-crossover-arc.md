# Reproducing Marino 2015 Fig 4A — the R_GP crossover arc

A four-study synthesis within the `repro-macrophage-polarization` investigation.
Marino et al. (2015, IAI 83:324–338) report that a TB granuloma's fate tracks its
**granuloma polarization ratio** R_GP — the lesion-wide mean of a per-macrophage
pro-/anti-inflammatory ratio R_MP. Their Fig 4A is a dynamic claim: **contained**
lesions carry a higher, M1-biased R_GP *early*, the two outcome classes' trajectories
later **cross**, and after ~day 170 contained lesions fall *below* disseminating ones
("excessive inflammation … may be detrimental"). Fig 4B shows the TNF/IL-10 ratio
ending higher in disseminating lesions.

These four studies ask, in sequence, how much of that dynamic picture a clean-room
GranSim-style lattice ABM (`viva-gransim`) reproduces — adding one documented
mechanism at a time, always at neutral parameters, never tuning a knob to the target
curve (provided-mechanisms-only).

The sweep is identical across all four for direct comparison: NF-κB signal 0.3–0.7 ×
12 seeds at `carrying_capacity=220` (60 granulomas), classified by final load
(contained <100, disseminating ≥100), with R_GP(t) averaged within each class.

## The ladder

### 1 · `macro-rgp-dynamics` — the association (verdict: qualified)

Added an `rgp` readout (a *measurement* of existing state, no new mechanism): the
mean over polarized M1+M2 macrophages of R_MP = pro-drive/anti-drive, the faithful
analog of Marino's R_MP = (STAT1+NF-κB)/(2·STAT3).

- **Reproduced:** contained granulomas carry a higher, M1-biased R_GP (pooled median
  2.82 vs 1.50, one-sided Mann–Whitney p ≈ 3×10⁻³; 1.59× early), honouring Marino's
  threshold of 1.
- **Not reproduced:** the late crossover, and day-scale timing (model time uncalibrated).
- **Mechanistic:** at a *fixed* signal (nfkb = 0.5) R_GP does **not** separate outcomes
  (2.15 vs 2.26, p ≈ 0.40) — R_GP's predictive power is entirely **signal-mediated**,
  the same intrinsic distal borderline-ness the investigation's outcome-side studies found.

### 2 · `macro-rgp-crossover` — the resolution half (verdict: qualified)

Turned on the two documented late mechanisms: **IL-10/STAT3** resolution (M2 secrete
IL-10 → raises the anti-inflammatory drive + suppresses TNF; Fig 4B) and **caseation**
(sustained TNF + bursting → necrotic core → no killing → Mtb reservoir; the
immunopathology cost).

- **Reproduced (new):** the contained group's R_GP now **resolves downward** over time
  (1.03 → 0.64, drop 0.38), where study 1's contained curve stayed flat-high —
  recovering Fig 4A's "early M1 bias that later resolves" shape.
- **Not reproduced:** the crossover. Contained stays above disseminating (late 0.64 vs
  0.40); caseation fires only ~1–2% at neutral parameters.
- **Diagnosis:** `nfkb_activation` is a **fixed external magnitude** gating polarization,
  so disseminating lesions are low-NF-κB / low-R_GP *by construction* — the opposite sign
  from Marino's high-inflammation disseminators. The missing piece is a dynamic TNF→NF-κB drive.

### 3 · `tnf-driven-nfkb-crossover` — the dynamic drive (verdict: refuted)

Supplied the proposed fix: local TNF raises the **effective** NF-κB per compartment
(`nfkb_eff = nfkb + (1-nfkb)·TNF/(TNF+k)`, the documented TNF→TNFR1→NF-κB feedback).

- **Confirmed live:** effective NF-κB lifts above baseline in both classes (contained
  0.52 → 0.72, disseminating 0.48 → 0.67).
- **Refuted (the follow-up hypothesis, not Marino):** still no crossover (contained R_GP
  3.19 > disseminating 1.80 late), TNF/IL-10 still inverted, and it *erased* the prior
  IL-10 resolution.
- **Deeper diagnosis:** high bacterial **load does not drive high TNF** here —
  disseminating lesions are M2-dominated with few TNF sources — and polarization is a
  **one-way early commitment**, so the load → TNF → NF-κB → R_GP chain breaks at its
  *first* link.

### 4 · `load-driven-tnf-reversible-polarization` — the coupled structural step (verdict: qualified)

Supplied both links study 3 identified: **load-driven TNF** (a macrophage's TNF output
scales with its intracellular bacterial burden) and **reversible polarization**
(bidirectional M2↔M1 plasticity, replacing the one-way lock).

- **Reproduced (new, first time):** the **over-inflammation disseminating lesion** —
  8 of 15 disseminating granulomas now carry a high, M1-biased late R_GP (mean ~7), and
  the disseminating class's R_GP *rises* over time (2.44 → 3.82). This is Marino's
  immunopathology route, absent from all three earlier studies and proven structurally
  impossible by study 3.
- **Not reproduced:** the ensemble-averaged crossover. Contained R_GP (8.16 late) still
  sits above disseminating (3.82); TNF/IL-10 still inverted (0.50 vs 0.21). The **same
  plasticity** that over-inflames failing lesions makes cleared lesions lock into pure M1
  so their R_GP **rises** (3.46 → 8.16) instead of resolving — overwhelming study 2's
  IL-10 resolution.

## What the arc establishes

**Reproduced, honestly:** the Fig 4A *association* (contained lesions carry a higher
R_GP), the contained-lesion *resolution* (IL-10 arm, study 2), and the
*over-inflammation disseminating lesion* (full chain, study 4) — each a genuine piece of
Marino's dynamic picture.

**Not reproduced:** the coordinated ensemble **crossover** and the Fig 4B TNF/IL-10
ordering.

**Why — the load-bearing conclusion.** The crossover is not one feature but the
coordination of two opposite-signed ones: by late time disseminating R_GP must rise
*above* contained while contained R_GP *falls*. Each documented mechanism moves one of
those curves — the IL-10 arm pulls contained lesions down (study 2); load-driven TNF +
reversible polarization pull disseminating lesions up (study 4) — but they cannot be
combined to move both the right way at once, because the plasticity that over-inflames
failing lesions is the *same* machinery that keeps cleared lesions locked M1 and rising.
The documented binary "gate-and-flip" mechanisms share machinery that pulls both outcome
classes the same way.

This localizes the remaining gap to a **model-class** step, not another switch. Marino's
macrophage is a continuous ODE whose STAT1/NF-κB/STAT3 state evolves smoothly with each
cell's signaling history; that lets disseminating and contained lesions diverge in
opposite directions and lets a cleared lesion wind its inflammation down once antigen is
withdrawn. A discrete gate-and-flip ABM caricature can reproduce either divergence but
not their coordination. The honest next step is a continuous, history-dependent
polarization state with stimulus-withdrawal resolution of M1 — a reduced analog of
Marino's ODE macrophage — not another binary mechanism, and certainly not tuning
plasticity to vanish in contained lesions only so the class averages happen to cross.

**Integrity note.** Across all four studies no mechanism was tuned, nor made
outcome-conditional, to force the figure. Three of the four verdicts are *qualified* and
one is *refuted*; each study reports what its neutral-parameter ensemble gave. The value
of the arc is the mechanistic ladder itself: it converts a vague "the crossover doesn't
reproduce" into a precise account of exactly which Marino mechanism each rung adds, what
it buys, and why the binary ABM hits a coordination ceiling the continuous ODE does not.

## How this connects to the rest of the investigation

The R_GP arc's signal-side finding — R_GP separates outcomes only *because* it tracks the
input signal (fixed-signal p ≈ 0.40, study 1) — is the mirror image of the investigation's
outcome-side result: the **proximal** NF-κB → M1 coupling is robust (M1 fraction
p < 10⁻⁶), while the **distal** signal → containment step is a strong but **borderline,
intrinsic** trend (p ≈ 0.06–0.11 across the carrying-capacity, clearance and fixed-count
studies). Both sides point at the same seam: the polarization → killing coupling is a
modeling choice of *steepness*, and R_GP inherits its predictive power from the signal
rather than adding independent information.
