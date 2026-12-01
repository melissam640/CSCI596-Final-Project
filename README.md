# Tobermorite-11 Å Compression

The motivation of this project is to simulate concrete under compression and 
visualize cracking. Tobermorite is a calcium silicate hydrate mineral that is 
an important binding agent in cement. When Portland cement is mixed with water, 
a tobermorite gel is formed that binds aggregate together and gives concrete 
its compressive strength. In this project, a Tobermorite-11 Å pillar is 
compressed. Two methods are used to simulate cracking: starting with an 
internal flaw, a penny crack, and clamping the ends of the pillar to create 
sideways tension.

<div align="center">
<img src="./images/compression-test-ex.png" alt="compression test example" width="30%">
<br/>
<sub><b>Figure 1:</b> Concrete compression test example.</sub>
</div>
<br/>

## Method

All runs use reactive molecular dynamics in LAMMPS with the ReaxFF Ca/Si/O/H force field 
(Manzano et al., 2012), on USC CARC Discovery. Each pillar is a cylinder carved from bulk 
tobermorite-11 Å (`info/tobe.xyz`) and charge-balanced by adding H to under-coordinated 
surface O (`build_pillar.py`). The protocol is the same for every run:

1. **Equilibrate** at 10 K: conjugate-gradient minimization, then a 5 ps Berendsen 
   thermostat and Nosé–Hoover NVT (the periodic penny pillar also gets 10 ps NPT along z). 
   The finite clamped pillars get an extra Langevin stage (`in.damp_finite`) to damp the 
   axial "ringing" mode before loading.
2. **Compress** uniaxially along the pillar axis at 10 K with a 0.25 fs timestep, 
   1 %/ps engineering strain rate, to 25–30 % strain.
3. **Analyse** the stress–strain curve (`plot_compare.py`), the per-atom von Mises shear 
   strain and broken Si–O / Ca–O bonds (`damage_map.py`), and, for the clamped pillars, the 
   transverse stress field (`stress_map.py`) and gauge strain (`gauge_strain.py`).

Low temperature keeps the material brittle. Full setup and run instructions are in 
`SETUP.md`.

### Penny crack

In real life, concrete has small imperfections from which cracks can begin to 
form. A penny crack, a flat circular crack, was added in one of the Ca sheets 
to represent one of these internal flaws. The crack was made by removing 133 
Ca. The goal was to observe cracking originating from the penny crack. The 
build used N = 125,917 atoms, Lz = 252 Å, and R0 = 43.72 Å. See `CRACK_PLAN.md` 
for more information on the penny crack tests.

### Clamped ends

The Poisson effect states that a solid squeezed along its length will get 
shorter and wider. Khodadad et al. (2026) proposes that splitting in a brittle 
material is driven by loading boundaries. Therefore, splitting should not start 
as the whole pillar widens uniformly. If the ends of the pillar cannot spread 
sideways, the middle still bulges, creating a region of sideways tension. This 
test removes the penny crack and clamps the ends of the pillar. An 8 Å layer of 
atoms at each end is made rigid. The build used N = 228,401 atoms, L = 240 Å, 
and R = 60 Å. See `SPLIT_PLAN.md` for more information on the clamped pillar 
tests.

## Results

### Penny crack

A shear band forms at the height of the penny crack. This band stays horizontal 
and the pillar exhibits a barreling failure mode. This was a similar result to 
testing a x10 smaller pillar.

<div align="center">
<img src="./images/penny.gif" alt="penny crack gif" width="50%">
<br/>
<sub>
    <b>Figure 2:</b> Compression of tobermorite pillar with penny crack. Ca, 
    Si, O, and H are shown in green, beige, red, and white respectively.
</sub>
</div>
<br/>

<div align="center">
<img src="./results/stress_strain_penny_R43.png" alt="penny crack stress-strain" width="50%">
<br/>
    <sub>
    <b>Figure 3:</b> Stress-strain graph for tobermorite pillar with penny 
    crack. Peak 20.6 GPa at 19.3% strain.
</sub>
</div>
<br/>

<div align="center">
<img src="./images/shear_slices_R43.png" alt="penny crack damage map" width="100%">
<br/>
<sub>
    <b>Figure 4:</b> Damage map for tobermorite pillar with penny crack. Shear 
    concentrates around the penny crack, forming a horizontal band after peak 
    compression.
</sub>
</div>
<br/>

### Clamped ends

The clamped pillar exhibited two symmetrical shear bands after tension builds 
in the middle of the pillar.

<div align="center">
    <img src="./images/clamped_R60_front.gif" alt="clamped pillar gif front" width="50%"><img src="./images/clamped_R60_left.gif" alt="clamped pillar gif left" width="50%">
<br/>
<sub>
    <b>Figures 5 (front) & 6 (left):</b> Compression of tobermorite pillar with 
    clamped ends. Ca, Si, O, and H are shown in green, beige, red, and white 
    respectively.
</sub>
</div>
<br/>

<div align="center">
<img src="./results/compare_split_R60_qs.png" alt="clamped pillar stress-strain" width="50%">
<br/>
<sub>
    <b>Figure 7:</b> Stress-strain graph for tobermorite pillar with clamped 
    ends. Peak 18.6 GPa at 14.6% strain.
</sub>
</div>
<br/>

<div align="center">
<img src="./images/shear_slices_R60.png" alt="clamped pillar damage map" width="100%">
<br/>
<sub>
    <b>Figure 8:</b> Damage map for tobermorite pillar with clamped ends. Shear 
    bands are shown forming near both of the clamped ends.
</sub>
</div>
<br/>

## Repo layout

```
.
├── README.md            project overview (this file)
├── SETUP.md             how to set up and run the workflow on CARC Discovery
├── CRACK_PLAN.md        penny-crack runs: design, run log and results
├── SPLIT_PLAN.md        clamped-pillar runs: design, run log and results
├── info/                bulk tobermorite-11 Å cell and ReaxFF force field
├── scripts/             pillar builder and analysis (stress-strain, damage, stress maps, grips)
├── inputs/              ReaxFF LAMMPS inputs (periodic and finite pillars)
├── slurm/               SLURM job scripts (run, build, analysis)
├── penny/               exact build files for the R = 43 Å penny-crack pillar
├── clamped/             builder and rotated cell for the finite clamped pillars
├── clayff/              ClayFF comparison inputs, scripts and job script
├── reference/           reference ReaxFF vs ClayFF runs for checking a rerun
├── results/             stress-strain data and plots from the runs
├── images/              figures and animations used in this README
└── lammps/              LAMMPS build used for the runs (local only, not tracked)
```

Trajectories and per-atom dumps (hundreds of MB per run) are not tracked. They are 
written to `/scratch1` and can be regenerated.

## References

> H. Manzano et al., *J. Am. Chem. Soc.*, vol. 134, p. 2208, 2012. (ReaxFF Ca/Si/O/H force field)

> M. Khodadad, F. Barthelat, J. D. Clayton, G. Gazonas, and K. Dayal, "Compressive Splitting in Brittle Solids: The Inverse of Wrinkling in Sheets," *Phys. Rev. Lett.*, vol. 137, no. 19, Nov. 2026. doi: 10.1103/j8x1-hy4t.

> F. Östlund et al., "Brittle-to-ductile transition in uniaxial compression of silicon pillars at room temperature," Adv. Funct. Mater., vol. 19, no. 15, pp. 2439–2444, Aug. 2009, doi: 10.1002/adfm.200900418.

> Z. Yuan, K. Nomura, and A. Nakano, "Core/shell structural transformation and brittle-to-ductile transition in nanowires," Appl. Phys. Lett., vol. 100, no. 15, Art. no. 153116, Apr. 2012, doi: 10.1063/1.3703303.

> A. Aditya et al., "Wrinkles, ridges, Miura-ori, and moiré patterns in MoSe₂ using neural networks," J. Phys. Chem. Lett., vol. 14, no. 7, pp. 1732–1739, Feb. 2023, doi: 10.1021/acs.jpclett.2c03539.

> K. Nomura et al., "Allegro-FM: Toward an equivariant foundation model for exascale molecular dynamics simulations," J. Phys. Chem. Lett., vol. 16, no. 25, pp. 6637–6644, Jun. 2025, doi: 10.1021/acs.jpclett.5c00605.

> I. Kanemasu and S. Ohmura, "Local structure and mechanical properties of 1.1 nm tobermorite under compression and recompression using ab initio molecular dynamics simulations," High Pressure Res., vol. 46, no. 4, pp. 436-444, Apr. 2026, doi: 10.1080/08957959.2026.2660933.

> I. Kanemasu, K. Nomura, and S. Ohmura, "Interatomic-potential dependence and quenching-rate effects on the structure and mechanical anisotropy of amorphous tobermorite," Mater. Res. Express, vol. 13, no. 12, Art. no. 125201, Jun. 2026, doi: 10.1088/2053-1591/ae79fb.

> P. Manjunatha, S. F. Masri, and A. Nakano, "Synthetic crack generation using dynamic programming and elastic deformation to enhance segmentation of concrete and pavement defects," Innov. Infrastruct. Solut., vol. 11, Art. no. 408, Jun. 2026, doi: 10.1007/s41062-026-02792-x.

> P. Manjunatha, S. F. Masri, and A. Nakano, "Graph-based synthetic crack generation via Dijkstra path tracing for concrete and pavement crack segmentation," Autom. Constr., vol. 190, Art. no. 107122, Oct. 2026, doi: 10.1016/j.autcon.2026.107122.