These variables control Fourier interpolation calculations (`lelphc -i --code=qe -F interpolate.in`).

=== "ph_save_dir"
    * **Type:** `STRING`
    * **Default:** `ph_save`
    * **Description:**
        Directory path containing the coarse-grid phonon save data to be read (plus `tensors.xml` and/or `quadrupole.fmt` if present).

=== "ph_save_interpolation_dir"
    * **Type:** `STRING`
    * **Default:** `ph_save_interpolation`
    * **Description:**
        Directory path where the interpolated `dyn*`, `dvscf*`, and `patterns.*.xml` files (along with copied metadata files) will be written.

=== "interpolate_dvscf"
    * **Type:** `LOGICAL`
    * **Default:** `True`
    * **Description:**
        If `True`, interpolates the perturbed Kohn–Sham potential ($\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}$) in addition to the dynamical matrices.

=== "nosym"
    * **Type:** `LOGICAL`
    * **Default:** `False`
    * **Description:**
        If `True`, crystal symmetries are not used to reduce the fine q-point grid; dynamical matrices and `dvscf` are written on the full Brillouin zone.

=== "asr"
    * **Type:** `STRING`
    * **Default:** `no`
    * **Description:**
        Specifies the Acoustic Sum Rule to apply to the interatomic force constant matrix:

        * `no`: No acoustic sum rule applied.
        * `simple`: Simple acoustic sum rule (corrects only the diagonal elements).
        * `crystal`: Translational acoustic sum rule imposed via orthogonal projection.
        * `all`: Translational and rotational acoustic sum rules imposed via orthogonal projection.
        * `all_huang`: *(recommended)* Translational, rotational, and Huang equilibrium-stress invariances imposed via orthogonal projection<sup><a href="#ref-asr-1">1</a></sup>.
    * **Reference:**
        <ol type="1" style="list-style-type: decimal;">
          <li id="ref-asr-1"><a href="https://doi.org/10.1038/s41524-022-00920-6">C. Lin, S. Poncé, and N. Marzari, <em>npj Comput. Mater.</em> <strong>8</strong>, 236 (2022)</a></li>
        </ol>

=== "zasr"
    * **Type:** `STRING`
    * **Default:** `no`
    * **Description:**
        Specifies the Acoustic Sum Rule to apply to Born effective charges:

        * `no`: No acoustic sum rule applied.
        * `simple`: Simple acoustic sum rule (corrects diagonal elements).
        * `crystal`: Acoustic sum rule imposed via orthogonal projection.

=== "loto"
    * **Type:** `LOGICAL`
    * **Default:** `False`
    * **Description:**
        If `True`, applies non-analytic (LO–TO splitting) corrections to the dynamical matrices at the $\Gamma$ point along `loto_dir`.

        Note that setting `loto = false` does **not** disable long-range dipole/quadrupole interpolation away from $\Gamma$; it only controls the non-analytic limit right at $\Gamma$. To completely remove long-range dipole treatment, remove or rename `tensors.xml` in `ph_save_dir`.

        If `qlist_file` is provided instead of `nq1`, `nq2`, `nq3`, then `loto` and `loto_dir` are ignored. See `qlist_file` for details.

=== "loto_dir"
    * **Type:** `REAL (Array of 3)`
    * **Default:** `0.0 0.0 0.0`
    * **Description:**
        A vector (in Cartesian units) specifying the direction approaching the $\Gamma$ point ($\mathbf{q} \to \mathbf{0}$) for LO–TO splitting.
        Internally, the code normalizes the vector.

        * Ignored if `loto = false` or if `qlist_file` is set.
        * If the magnitude of the vector is smaller than $10^{-6}$, it is ignored and treated as `loto = false`.
        * **Format:** Three space-separated floats.
        * **Example:** `loto_dir = 1.0 0.0 0.0` (along the $x$-axis)

=== "nq1"
    * **Type:** `INTEGER`
    * **Default:** `1`
    * **Description:**
        Dimension of the fine q-point grid along reciprocal lattice vector $\mathbf{b}_1$.

=== "nq2"
    * **Type:** `INTEGER`
    * **Default:** `1`
    * **Description:**
        Dimension of the fine q-point grid along reciprocal lattice vector $\mathbf{b}_2$.

=== "nq3"
    * **Type:** `INTEGER`
    * **Default:** `1`
    * **Description:**
        Dimension of the fine q-point grid along reciprocal lattice vector $\mathbf{b}_3$.

=== "write_dVbare"
    * **Type:** `LOGICAL`
    * **Default:** `False`
    * **Description:**
        If `True`, writes the local part of the bare potential change ($e^{-i\mathbf{q}\cdot\mathbf{r}}\partial_{\mathbf{q}\nu} V_{\mathrm{loc}}(\mathbf{r})$) to `ndb.dVbare` along with interpolated frequencies, polarization vectors, and q-points.

        Note: if `write_dVbare = True` and `interpolate_dvscf = False`, `dyn*` files are not written.

=== "eta_induced"
    * **Type:** `REAL`
    * **Default:** `1.0`
    * **Description:**
        Range-separation (Ewald) parameter for separating long-range and short-range induced potentials during interpolation of $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}$<sup><a href="#ref-eta-induced-1">1</a>–<a href="#ref-eta-induced-3">3</a></sup>.

        * Should be positive (negative values are converted with `fabs`). For 2D systems, values `< 1.0` are clamped to `1.0` with a warning to maintain stability.
        * In 3D, a Gaussian decay factor $e^{-\frac{(\mathbf{q}+\mathbf{G})\cdot\boldsymbol{\epsilon}^\infty\cdot(\mathbf{q}+\mathbf{G})}{4\eta_{\text{induced}}}}$ is applied to the induced dipole/quadrupole term (and $e^{-\frac{|\mathbf{q}+\mathbf{G}|^2}{4\eta_{\text{bare}}}}$ with $\eta_{\text{bare}}=1.0$ for the bare monopole term).
        * In 2D, the macroscopic decay uses $1 - \tanh\!\left(\frac{|\mathbf{q}+\mathbf{G}|_{\parallel} L}{2}\right)$ with $L = 4\pi\alpha_{\perp} \times 1.001 \times \eta_{\text{induced}}$.
    * **References:**
        <ol type="1" style="list-style-type: decimal;">
          <li id="ref-eta-induced-1"><a href="https://doi.org/10.1103/PhysRevLett.115.176401">C. Verdi and F. Giustino, <em>Phys. Rev. Lett.</em> <strong>115</strong>, 176401 (2015)</a></li>
          <li id="ref-eta-induced-2"><a href="https://doi.org/10.1103/PhysRevLett.125.136601">G. Brunin <em>et al.</em>, <em>Phys. Rev. Lett.</em> <strong>125</strong>, 136601 (2020)</a></li>
          <li id="ref-eta-induced-3"><a href="https://doi.org/10.1103/PhysRevX.11.041027">M. Royo and M. Stengel, <em>Phys. Rev. X</em> <strong>11</strong>, 041027 (2021)</a></li>
        </ol>

=== "eta_ph"
    * **Type:** `REAL`
    * **Default:** `1.0`
    * **Description:**
        Range-separation (Ewald) parameter for separating long-range and short-range interatomic force constants during dynamical matrix interpolation<sup><a href="#ref-eta-ph-1">1</a>,<a href="#ref-eta-ph-2">2</a></sup>.

        * Should be positive (negative values are converted with `fabs`). For 2D systems, values `< 1.0` are clamped to `1.0` with a warning.
        * In 3D, the Gaussian decay factor is $e^{-\frac{(\mathbf{q}+\mathbf{G})\cdot\boldsymbol{\epsilon}^\infty\cdot(\mathbf{q}+\mathbf{G})}{4\eta_{\text{ph}}}}$.
        * In 2D, the decay uses $1 - \tanh\!\left(\frac{|\mathbf{q}+\mathbf{G}|_{\parallel} L}{2}\right)$ with $L = 4\pi\alpha_{\perp} \times 1.001 \times \eta_{\text{ph}}$.
    * **References:**
        <ol type="1" style="list-style-type: decimal;">
          <li id="ref-eta-ph-1"><a href="https://doi.org/10.1103/PhysRevB.55.10355">X. Gonze and C. Lee, <em>Phys. Rev. B</em> <strong>55</strong>, 10355–10368 (1997)</a></li>
          <li id="ref-eta-ph-2"><a href="https://doi.org/10.1021/acs.nanolett.7b01090">T. Sohier, M. Gibertini, M. Calandra, F. Mauri, and N. Marzari, <em>Nano Lett.</em> <strong>17</strong>, 3758–3763 (2017)</a></li>
        </ol>

=== "qlist_file"
    * **Type:** `STRING`
    * **Default:** `""`
    * **Description:**
        Filename containing a custom list of q-points (in reduced/crystal coordinates) to interpolate instead of the uniform grid `(nq1, nq2, nq3)`.

        * **Format:**
          ```text
          Number_of_qpoints
          Q1x Q1y Q1z
          Q2x Q2y Q2z
          # Lines starting with # are comments and skipped
          ```

        !!! warning "Note on LO–TO splitting"
            When `qlist_file` is provided, `loto` and `loto_dir` are ignored. To capture LO–TO splitting along a path, displace the $\Gamma$ point slightly in the desired approach direction, $\mathbf{q} = \Gamma + \boldsymbol{\epsilon}$, with a small Cartesian norm such as $|\boldsymbol{\epsilon}_{\mathrm{cart}}| \approx 10^{-4}$.
