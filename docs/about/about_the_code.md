# About LetzElPhC

**LetzElPhC** (*Lëtzebuerg Electron-Phonon Code*) is an open-source C99 code that computes electron–phonon coupling matrix elements from Density Functional Theory (DFT) and Density Functional Perturbation Theory (DFPT) outputs<sup><a href="#ref-1">1</a>,<a href="#ref-2">2</a></sup>.

Currently, it supports **Quantum ESPRESSO**<sup><a href="#ref-3">3</a>,<a href="#ref-4">4</a></sup> within the **norm-conserving pseudopotential** framework, interfacing directly with **Yambo** (version 5.2 and above)<sup><a href="#ref-5">5</a>,<a href="#ref-6">6</a></sup>.

It reads Kohn–Sham wavefunctions directly from Yambo `SAVE` databases and outputs electronic representation matrices $\mathcal{D}_{\mathbf{k}}(g)$ (`ndb.Dmats`) to preserve crystal symmetries without phase ambiguities when interfacing with other Yambo quantities<sup><a href="#ref-7">7</a></sup>. It also provides 3D and 2D Fourier interpolation of dynamical matrices and $\partial_{\mathbf{q}\nu} V_{\mathrm{scf}}(\mathbf{r})$<sup><a href="#ref-8">8</a>–<a href="#ref-13">13</a></sup> with dipole and dynamical quadrupole long-range corrections<sup><a href="#ref-14">14</a>–<a href="#ref-17">17</a></sup>, enforces translational, rotational, and Huang acoustic sum rules<sup><a href="#ref-18">18</a></sup>, and scales across workstations and HPC clusters via hybrid MPI/OpenMP parallelization and parallel NetCDF-4/HDF5 I/O.

The code is released under the [**MIT license**](license.md) and hosted on GitHub at [yambo-code/LetzElPhC](https://github.com/yambo-code/LetzElPhC). Users are responsible for ensuring compliance with the license terms of the FFT backend they choose.

---

## References

1. <a id="ref-1"></a>[X. Gonze, *Phys. Rev. A* **52**, 1096–1114 (1995)](https://doi.org/10.1103/PhysRevA.52.1096)
2. <a id="ref-2"></a>[S. Baroni, S. de Gironcoli, A. Dal Corso, and P. Giannozzi, *Rev. Mod. Phys.* **73**, 515–562 (2001)](https://doi.org/10.1103/RevModPhys.73.515)
3. <a id="ref-3"></a>[P. Giannozzi *et al.*, *J. Phys.: Condens. Matter* **21**, 395502 (2009)](https://doi.org/10.1088/0953-8984/21/39/395502)
4. <a id="ref-4"></a>[P. Giannozzi *et al.*, *J. Phys.: Condens. Matter* **29**, 465901 (2017)](https://doi.org/10.1088/1361-648X/aa8f79)
5. <a id="ref-5"></a>[A. Marini, C. Hogan, M. Grüning, and D. Varsano, *Comput. Phys. Commun.* **180**, 1392–1403 (2009)](https://doi.org/10.1016/j.cpc.2009.02.003)
6. <a id="ref-6"></a>[D. Sangalli *et al.*, *J. Phys.: Condens. Matter* **31**, 325902 (2019)](https://doi.org/10.1088/1361-648X/ab15d0)
7. <a id="ref-7"></a>[M. Nalabothula, D. Sangalli, F. Paleari, S. Reichardt, and L. Wirtz, *Phys. Rev. B* **113**, 205130 (2026)](https://doi.org/10.1103/7h2w-ys9h)
8. <a id="ref-8"></a>[X. Gonze and C. Lee, *Phys. Rev. B* **55**, 10355–10368 (1997)](https://doi.org/10.1103/PhysRevB.55.10355)
9. <a id="ref-9"></a>[A. Eiguren and C. Ambrosch-Draxl, *Phys. Rev. B* **78**, 045124 (2008)](https://doi.org/10.1103/PhysRevB.78.045124)
10. <a id="ref-10"></a>[C. Verdi and F. Giustino, *Phys. Rev. Lett.* **115**, 176401 (2015)](https://doi.org/10.1103/PhysRevLett.115.176401)
11. <a id="ref-11"></a>[J. Sjakste, N. Vast, M. Calandra, and F. Mauri, *Phys. Rev. B* **92**, 054307 (2015)](https://doi.org/10.1103/PhysRevB.92.054307)
12. <a id="ref-12"></a>[T. Sohier, M. Gibertini, M. Calandra, F. Mauri, and N. Marzari, *Nano Lett.* **17**, 3758–3763 (2017)](https://doi.org/10.1021/acs.nanolett.7b01090)
13. <a id="ref-13"></a>[S. Poncé, M. Royo, M. Stengel, N. Marzari, and M. Gibertini, *Phys. Rev. B* **107**, 155424 (2023)](https://doi.org/10.1103/PhysRevB.107.155424)
14. <a id="ref-14"></a>[M. Royo and M. Stengel, *Phys. Rev. X* **9**, 021050 (2019)](https://doi.org/10.1103/PhysRevX.9.021050)
15. <a id="ref-15"></a>[M. Royo and M. Stengel, *Phys. Rev. X* **11**, 041027 (2021)](https://doi.org/10.1103/PhysRevX.11.041027)
16. <a id="ref-16"></a>[G. Brunin *et al.*, *Phys. Rev. Lett.* **125**, 136601 (2020)](https://doi.org/10.1103/PhysRevLett.125.136601)
17. <a id="ref-17"></a>[V. A. Jhalani, J.-J. Zhou, J. Park, C. E. Dreyer, and M. Bernardi, *Phys. Rev. Lett.* **125**, 136602 (2020)](https://doi.org/10.1103/PhysRevLett.125.136602)
18. <a id="ref-18"></a>[C. Lin, S. Poncé, and N. Marzari, *npj Comput. Mater.* **8**, 236 (2022)](https://doi.org/10.1038/s41524-022-00920-6)
