<div class="letz-hero" markdown>
![LetzElPhC Logo](assets/logo.png)

<div class="letz-badges">
  <a href="https://opensource.org/licenses/MIT"><img alt="License: MIT" src="https://img.shields.io/badge/License-MIT-blue.svg"></a>
  <a href="https://github.com/yambo-code/LetzElPhC"><img alt="GitHub" src="https://img.shields.io/badge/GitHub-yambo--code%2FLetzElPhC-181717.svg"></a>
</div>

<div class="letz-cta">
  <a class="md-button md-button--primary" href="install_usage/install/">Install</a>
  <a class="md-button" href="tutorials/electron_phonon/">Tutorials</a>
  <a class="md-button" href="inputs_outputs/elph_inputs/">Input Variables</a>
</div>
</div>

---

<div class="letz-carousel" role="region" aria-roledescription="carousel" aria-label="Example results" data-interval="3000" tabindex="0">
  <button class="letz-carousel__btn letz-carousel__btn--prev" type="button" aria-label="Previous figure">&#8249;</button>
  <div class="letz-carousel__viewport">
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide is-active" aria-hidden="false">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_elph_light.png" alt="Electron-phonon coupling in monolayer WSe2">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_elph_dark.png" alt="Electron-phonon coupling in monolayer WSe2">
      </div>
      <figcaption>Electron–phonon coupling in monolayer WSe<sub>2</sub></figcaption>
    </figure>
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide" aria-hidden="true">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_exph_light.png" alt="Exciton-phonon coupling in monolayer WSe2">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_exph_dark.png" alt="Exciton-phonon coupling in monolayer WSe2">
      </div>
      <figcaption>Exciton–phonon coupling in monolayer WSe<sub>2</sub></figcaption>
    </figure>
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide" aria-hidden="true">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_interp_light.png" alt="Fourier interpolation of electron-phonon matrix elements in bulk silicon">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_interp_dark.png" alt="Fourier interpolation of electron-phonon matrix elements in bulk silicon">
      </div>
      <figcaption>Fourier interpolation of electron–phonon matrix elements in bulk silicon</figcaption>
    </figure>
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide" aria-hidden="true">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_raman_light.png" alt="Resonant Raman scattering in monolayer WSe2">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_raman_dark.png" alt="Resonant Raman scattering in monolayer WSe2">
      </div>
      <figcaption>Resonant Raman scattering in monolayer WSe<sub>2</sub></figcaption>
    </figure>
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide" aria-hidden="true">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_pl_light.png" alt="Phonon-assisted luminescence in cubic AgBr">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_pl_dark.png" alt="Phonon-assisted luminescence in cubic AgBr">
      </div>
      <figcaption>Phonon-assisted luminescence in cubic AgBr</figcaption>
    </figure>
    <figure class="letz-figure letz-figure--transparent letz-figure--centered letz-carousel__slide" aria-hidden="true">
      <div class="letz-carousel__stage">
        <img class="letz-img-light" src="assets/figures/carousel/carousel_scaling_light.png" alt="Strong scaling in monolayer WSe2">
        <img class="letz-img-dark" src="assets/figures/carousel/carousel_scaling_dark.png" alt="Strong scaling in monolayer WSe2">
      </div>
      <figcaption>Strong scaling in monolayer WSe<sub>2</sub> (8 to 8,192 CPUs)</figcaption>
    </figure>
  </div>
  <button class="letz-carousel__btn letz-carousel__btn--next" type="button" aria-label="Next figure">&#8250;</button>
  <div class="letz-carousel__dots" role="tablist" aria-label="Choose figure">
    <button class="letz-carousel__dot is-active" type="button" role="tab" aria-label="Electron-phonon coupling" aria-selected="true"></button>
    <button class="letz-carousel__dot" type="button" role="tab" aria-label="Exciton-phonon coupling" aria-selected="false"></button>
    <button class="letz-carousel__dot" type="button" role="tab" aria-label="Fourier interpolation" aria-selected="false"></button>
    <button class="letz-carousel__dot" type="button" role="tab" aria-label="Resonant Raman" aria-selected="false"></button>
    <button class="letz-carousel__dot" type="button" role="tab" aria-label="Phonon-assisted luminescence" aria-selected="false"></button>
    <button class="letz-carousel__dot" type="button" role="tab" aria-label="Strong scaling" aria-selected="false"></button>
  </div>
</div>

---

## Key Capabilities

<div class="grid cards" markdown>

- **Symmetry & Gauge Consistency**

    Reads Bloch states from Yambo `SAVE` databases, preserving full crystal symmetries without phase ambiguities when interfacing with other quantities from Yambo.

- **3D & 2D Fourier Interpolation**

    Interpolates dynamical matrices and $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}(\mathbf{r})$ onto dense grids or paths with dipole and quadrupole long-range corrections, along with translational, rotational, and Huang acoustic sum rules (ASR).

- **Parallelism & Efficient I/O**

    Hybrid MPI/OpenMP parallelization with parallel NetCDF-4/HDF5 I/O.

- **Exciton–Phonon Coupling & Optical Spectroscopy**

    Computes exciton–phonon coupling matrix elements across finite momentum grids for optical spectroscopies such as resonant Raman scattering and phonon-assisted luminescence.

</div>
