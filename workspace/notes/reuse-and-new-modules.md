# Simulator reuse plan & new modules
Reuse-first: every paper's formalisms map onto existing `viva-` simulators where one exists; the host-immunity lattice ABM is the one gap, shared across the three TB papers.

## Per-paper reuse mapping

### repro-cd4-tcell-platform (wertheim2021cd4)
| Formalism (original) | Reuse | Note |
|---|---|---|
| Boolean / logical signaling + GRN (73 nodes, Cell Collective) | `viva-maboss` | Cell Collective model exports to SBML-qual; direct ingest. |
| Genome-scale metabolism, 5 phenotype FBA models (Recon 2.2 / GIMME, COBRA) | `viva-cobra` | COBRApy-native; GIMME context extraction + LP objective swap. |
| Compartmental cytokine ODEs (33 eqns, 3 compartments) | `viva-tellurium` | SBML/Antimony ODE systems; RoadRunner integrator. |

**New module needed:** Well-mixed CD4+ T-cell **population ABM** — agents each carry an embedded Boolean+FBA cell model; no catalog ABM fits a non-spatial population. Wrap a general ABM engine (Mesa) or author a bespoke population-agent Step. The Monte-Carlo coupling that steps signaling->metabolism->agent-rates->cytokine-ODEs is itself supplied by the composite orchestration.

### repro-macrophage-polarization (marino2015macrophage)
| Formalism (original) | Reuse | Note |
|---|---|---|
| NF-kB + STAT1/STAT3 signaling modules | `viva-multiscale-nfkb` | Purpose-built multiscale NF-kB module — strongest match for the signaling core. |
| Intracellular TNF / IL-10 receptor-binding ODEs | `viva-tellurium` | Per-cell receptor-ligand ODEs; viva-copasi as alternative. |
| Secreted cytokine/chemokine reaction-diffusion on the grid | `viva-fipy` | Finite-difference diffusion; viva-reaction-transport as alternative. |

**New module needed:** GranSim-style **host-immunity lattice ABM** (100x100 grid, 20um microcompartments, macrophage states M0/M1/M2/M1M2 + T cells, chemotaxis). No catalog simulator reproduces GranSim; recommended path is to wrap the Kirschner-lab GranSim C++ engine as `viva-gransim` rather than approximate with viva-cpm/viva-artistoo (Potts != microcompartment agents).

### repro-mtb-sterilization (pienaar2016multiscale)
| Formalism (original) | Reuse | Note |
|---|---|---|
| Genome-scale constraint-based metabolism (GSMN-TB), static + dynamic/pseudo-steady FBA | `viva-cobra` | COBRApy FBA; dynamic/O2-switched-objective path fits the dynamic CBM. viva-comets if spatial community FBA wanted. |
| O2 / glucose / TAG reaction-diffusion fields | `viva-fipy` | Finite-volume reaction-diffusion; viva-reaction-transport / viva-fenics as alternatives. |
| Per-bacterium biomass/lipid update (discrete-time difference eqns) | `custom Step` | Lightweight difference equations, not stiff ODEs or RBM — author a small Step (optionally via viva-tellurium if an ODE form is wanted). |

**New module needed:** GranSim **host-immunity lattice ABM** (macrophages, T cells, chemotaxis, emergent granuloma; each Mtb a discrete agent with biomass+lipid). Same new `viva-gransim` module as the Marino and Sershen investigations; nearest catalog paradigms viva-tumor-tcell / viva-idynomics2 are reference only.

### repro-granuloma-hypoxia (sershen2016oxygen)
| Formalism (original) | Reuse | Note |
|---|---|---|
| Mtb metabolic model (63-eqn TCA/ETC/glyoxylate, MM kinetics, originally BioXyce) | `viva-tellurium` | SBML/MM ODE network via RoadRunner; viva-copasi / viva-julia-diffeqs as alternatives. |
| Oxygen field (steady-state Poisson) + cytokine/chemokine diffusion (transient PDE) | `viva-fipy` | Finite-difference diffusion + steady-state elliptic solve; viva-reaction-transport / viva-fenics alternatives. |
| Monod growth coupling (ATP, NAD/NADH -> growth/death) | `custom Step` | Small coupling Step linking metabolic outputs to per-cell growth. |

**New module needed:** TB immune **lattice ABM** (ABM-PHYS: 100x100 grid, 20um cells; macrophages, T cells, bacteria; bespoke Python/C++ Segovia-Juarez/Ray rule set). No catalog equivalent — same `viva-gransim`-class new module; viva-tumor-tcell is reference only.

## Shared new module
- **`viva-gransim`** — wrap the Kirschner-lab GranSim C++ lattice-ABM engine (malthus.micro.med.umich.edu/GranSim). Serves the three TB papers (marino, pienaar, sershen). Catalog ABMs (viva-cpm, viva-artistoo, viva-tumor-tcell, viva-idynomics2) are Potts/tumor/microbial and are reference-only, not drop-in.
- **population-ABM Step** — well-mixed CD4+ T-cell population for wertheim2021cd4 (agents embed a Boolean+FBA cell model); wrap Mesa or author a bespoke Step.
