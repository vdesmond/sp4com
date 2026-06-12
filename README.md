# Signal Processing for Communications (SP4COM)

Course assignments from EURECOM's Signal Processing for Communications program.

This repository contains three homeworks and one technical project covering spatial/spatiotemporal processing, interference cancellation, diversity combining, equalization, and multi-user MISO beamforming.

## Structure

Each assignment includes:
- `main.tex` — Complete theoretical derivations and solutions
- `report.pdf` — Compiled academic report
- `hwN.pdf` / `tp1.pdf` — Original assignment specification

---

## Assignments

### [Homework 1: Spatial Processing — Linear Interference Cancellation](hw1/)
Derivations for linear spatial interference cancellation receivers, covering the fourth-moment computation of the channel estimation error for performance analysis.

---

### [Homework 2: Spatial Diversity and Spatiotemporal Equalization](hw2/)
Analysis of spatiotemporal channel models and equalizer performance. Covers:
- Matched filter bound (MFB) and SNR of the linear MMSE-ZF equalizer
- Interference-cancelling matched filter (ICMF): implementation consequences and interferer capacity
- Separable vs. paraunitary spatiotemporal channels: frequency response, MFB, and SNR comparisons
- Scaling of MFB and SNR with the number of receive antennas in the paraunitary case

---

### [Homework 3: Multi-User MISO Downlink — Reduced-Order Zero-Forcing Beamforming](hw3/)
End-to-end derivation of a reduced-order zero-forcing beamformer for multi-user MISO downlink. Covers:
- SINR and degrees of freedom under reduced-order ZF constraints
- Projection operators onto the channel range space and its orthogonal complement
- Closed-form reduced-order beamformer and its signal/interference power
- Average signal power scaling vs. ZF order

---

### [Technical Project: TP1 — Spatial Linear Interference Cancellation](tp1/)
MATLAB implementation and simulation study of spatial linear interference cancellation receivers.

- `code/` — MATLAB scripts (signal generation, per-part implementations)
- `imgs/` — Constellation and convergence plots used in the report

---

Authored by **Vignesh Mohan** (vignesh.mohan@eurecom.fr)
