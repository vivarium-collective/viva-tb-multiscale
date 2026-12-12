# Grounding brief — marino2015macrophage (figures, model structure, reuse)

Source: Marino, Cilfone, Mattila, Linderman, Flynn, Kirschner (2015), *Macrophage
Polarization Drives Granuloma Outcome during Mycobacterium tuberculosis Infection*,
Infection and Immunity 83(1):324–338. PDF in `references/papers/marino2015macrophage.pdf`.

This brief is **grounding for figure reproduction** — the paper's real figures,
scales, and validation data. It does not contain any simulation results of ours;
all of our claims must stay simulation-deferred until runs exist.

## Key reproduction-target figures
- **Fig 4 (central).** Granuloma polarization ratio R_GP over time, contained
  (n=377) vs disseminated (n=1119); trajectories diverge ~day 70–130 and again
  after day 170. Panel B: TNF/IL-10 molecule ratio by outcome. Model prediction.
- **Fig 3.** Per-granuloma CFU vs R_GP over time, contained vs disseminating
  (LHS 500 sets × 3 reps). Containment threshold: CFU < 2×10^4 at day 200.
- **Fig 7 (central).** Gene-transcription dynamics: the signal **activation
  interval δ** differs significantly between outcome groups across STAT1/STAT3/
  NF-κB pathways, while signal **strength** does not. "Short NF-κB signal
  activation intervals ↔ stable necrotic granulomas, low CFU."
- **Fig 2 (validation).** In-silico granuloma spatial map of M1-like
  (STAT1/NF-κB) vs M2-like (STAT3) macrophages at day 200, compared qualitatively
  to pSTAT1/pSTAT3/CD163 immunostained cynomolgus macaque granulomas.
- Fig 5 (support): macrophage time courses (total, %M0, %infected, %M1) by outcome.
- Fig 6 (support): lymphocyte time courses (total, IFN-γ+ T, cytotoxic T, Treg).

## Model structure by scale (GranSim lineage)
- **Lattice ABM (tissue/cellular):** 2×2 mm lung section = 100×100 grid of 20 µm
  microcompartments, 200-day run, 10-min step, seeded with one infected macrophage
  at center. Agents: macrophages (states M0/M1/M2/M1M2 + infected) and T cells;
  movement, recruitment, cytokine/chemokine diffusion on the lattice.
- **Intracellular ODEs (molecular):** per-cell TNF and IL-10 receptor–ligand
  binding dynamics (cytokine sensing/secretion).
- **Signaling (NF-κB + STAT):** simplified STAT1, STAT3, NF-κB modules — each a
  nuclear-phospho species (N) + response species (R), activated via Poisson
  processes with rate constants/thresholds; activation interval δ and strength β
  set three gene-expression regimes. STAT1←IFN-γ, STAT3←IL-10, NF-κB←TNF.
- **Polarization coupling:** per-macrophage ratio R_MP = pro-inflammatory
  (STAT1R + NF-κBR) vs anti-inflammatory (STAT3R), normalized 0–1, threshold 1;
  R_GP = mean R_MP over non-M0 macrophages in the lesion. Secretion and
  bactericidal activity scale with log(R_MP).
- **UA/SA:** Latin hypercube, 500 sets × 3 reps; PRCC sensitivity.

## Validation data
- Cynomolgus macaque (NHP) granulomas (M. tuberculosis Erdman): pSTAT1, pSTAT3,
  CD163 IHC/confocal (Fig 2 spatial comparison).
- NHP per-granuloma CFU at 4 weeks: median ~2×10^4 (range 10^2–10^6) → containment threshold.
- STAT1/STAT3/NF-κB literature for parameter ranges (Table 1).

## Reuse-first mapping (existing viva- simulators)
- NF-κB + STAT1/STAT3 signaling → **viva-multiscale-nfkb** (purpose-built; strongest match).
- Intracellular TNF/IL-10 receptor-binding ODEs → **viva-tellurium** (viva-copasi alt).
- Secreted cytokine/chemokine reaction-diffusion on the grid → **viva-fipy**
  (viva-reaction-transport alt).
- Host-immunity lattice ABM (GranSim microcompartment agents) → **new module**
  (wrap Kirschner-lab GranSim C++ as `viva-gransim`); viva-cpm / viva-artistoo are
  Potts, not microcompartment agents, so reference-only.
