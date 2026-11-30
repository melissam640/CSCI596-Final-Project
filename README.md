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
atoms at each end is made rigid. These builds used N = 8,969 atoms, L = 80 Å, 
and R = 20 Å and N = 228,401 atoms, L = 240 Å, and R = 60 Å. The larger pillar 
is about x25 the size of the smaller pillar. See `SPLIT_PLAN.md` for more 
information on the clamped pillar tests.

## Results

### Penny crack

A shear band forms at the height of the penny crack. This band stays horizontal 
and the pillar exhibits a barreling failure mode. This was a similar result to 
testing a x10 smaller pillar. The second method attempted to modify the design 
to show brittle axial splitting.

<div align="center">
<img src="./images/penny.gif" alt="penny crack video" width="50%">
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

Neither clamped pillar split axially. The small pillar (R = 20 Å) peaks at 
19.6 GPa at 14.6 % strain and then drops to 12.0 GPa by 20 %. It fails by 
shear and barreling in the middle of the pillar, similar to the penny crack 
runs. The large pillar (R = 60 Å) peaks at 19.4 GPa at 17.0 % strain and then 
plateaus at about 19 GPa up to 25 %. It fails by a horizontal crush band just 
under the top grip. The sideways-tension region predicted by Khodadad et al. 
is too weak to be clearly separated from noise in either pillar.

The large pillar was not loaded quasi-statically. At the same strain rate, its 
top grip moves 3× faster than the small pillar's, and the stress wave takes 3× 
longer to cross it. The top end carried about 6.5 GPa more stress than the 
bottom before the peak, which explains why the crush band forms at the top. A 
rerun at 0.33 %/ps with deeper grips is in progress (see `SPLIT_PLAN.md`).

<div align="center">
<img src="./images/clamped_R20.gif" alt="clamped small pillar video" width="50%">
<br/>
<sub>
    <b>Figure 5:</b> Compression of 8,969 atoms tobermorite pillar with clamped 
    ends. Ca, Si, O, and H are shown in green, beige, red, and white 
    respectively.
</sub>
</div>
<br/>

<div align="center">
<img src="./results/stress_strain_clamped_R20.png" alt="clamped small pillar stress-strain" width="50%">
<br/>
<sub>
    <b>Figure 6:</b> Stress-strain graph for 8,969 atoms tobermorite pillar 
    with clamped ends.
</sub>
</div>
<br/>

<div align="center">
<img src="./images/clamped_R60.gif" alt="clamped large pillar video" width="50%">
<br/>
<sub>
    <b>Figure 7:</b> (Left side) Compression of 228,401 atoms tobermorite 
    pillar with clamped ends. Ca, Si, O, and H are shown in green, beige, red, 
    and white respectively.
</sub>
</div>
<br/>

<div align="center">
<img src="./results/stress_strain_clamped_R60.png" alt="clamped large pillar stress-strain" width="50%">
<br/>
<sub>
    <b>Figure 8:</b> Stress-strain graph for 228,401 atoms tobermorite pillar 
    with clamped ends.
</sub>
</div>
<br/>

<div align="center">
<img src="./images/shear_slices_R60.png" alt="clamped large pillar damage map" width="100%">
<br/>
<sub>
    <b>Figure 9:</b> Damage map for 228,401 atoms tobermorite pillar with 
    clamped ends.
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

> M. Khodadad, F. Barthelat, J. D. Clayton, G. Gazonas, and K. Dayal, 
> "Compressive Splitting in Brittle Solids: The Inverse of Wrinkling in Sheets," 
> *Physical Review Letters*, vol. 137, no. 19, Nov. 2026. doi: 10.1103/j8x1-hy4t
