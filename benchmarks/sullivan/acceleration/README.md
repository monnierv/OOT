# Sullivan Fig. 2(a,b) acceleration benchmark

## Configuration

| Quantity | Archived Fig. 2 calculation |
|---|---|
| Species | \(^{174}\mathrm{Yb}\), \(J_g=0\rightarrow J_e=1\) |
| Cooling wavelength, linewidth | 398.911419 nm, \(\Gamma_c/(2\pi)=29.13\) MHz |
| Cooling detuning | \(-\Gamma_c/2\) |
| Cooling saturation | 0.010 per beam, six beams contributing to saturation |
| Cooling envelope parameter | \(1/x_0=k_c\), used numerically as a waist with SI coordinates, giving effectively uniform intensity on this grid |
| Cooling helicity parameters, in archived beam order | \((+1,+1,-1,-1,-1,-1)\) for \(+z,-z,+x,-x,+y,-y\) |
| Shift optics | Four incoherently added quad fields, 1 cm auxiliary waist and lobe separation, \(|\Delta_s|=10\Gamma_s\) |
| Auxiliary total power | 2.007110 W from \(S_s=480\) and the archived saturation-to-power conversion |
| Matched MOT gradient | \(G_{zz}=-10.662050\) G/cm in the archive's field convention |
| Grid | \(100\times90\), \(z/w\in[-2,2]\), \(v_z\in[-23.240579,+23.240579]\) m/s |

The paper's p. L051101-3 caption gives \(S_c=0.1\), 2 W, and 11 G/cm.
The public Fig. 2 script calls the cooling constructor with \(S=0.01\)
and uses a 29.13 MHz cooling linewidth in place of the nominal
\(1.76\times10^8\ \mathrm{s^{-1}}\) angular linewidth stated on p. L051101-2.
The archived saturation reproduces the rendered figure's approximately
\(4.0\times10^3\ \mathrm{m/s^2}\) peak. Substituting only \(S_c=0.1\) on the
same grid raises the peak to about \(2.40\times10^4\ \mathrm{m/s^2}\).
No parameter was fitted to either map. The separate APS supplemental URL
remained inaccessible. [Published paper](https://doi.org/10.1103/hb72-ym3s) · [APS supplement](https://link.aps.org/supplemental/10.1103/hb72-ym3s) · [Zenodo source and figure](https://zenodo.org/records/18776108)

## Rate and force

For each cooling beam, the archived model projects its circular
polarization onto \(m=-1,0,+1\) about the local field direction. If
\(\zeta_i=\hat{k}_i\cdot\hat{B}\) and \(p_i\) is its archived helicity
parameter, the three line weights are
\(((1+p_i\zeta_i)^2/4,(1-\zeta_i^2)/2,(1-p_i\zeta_i)^2/4)\).
Each sublevel uses the detuning
\(\Delta_{im}=\Delta_c-\mathbf k_i\cdot\mathbf v-mg_J\mu_B|B|/\hbar\)
and rate
\((\Gamma_c/2)s_i\xi_{im}/[1+\sum_j s_j+4(\Delta_{im}/\Gamma_c)^2]\).
Momentum per absorption is \(\hbar\mathbf k_i\).
On axis, only the two axial beams contribute momentum along \(z\), and
each couples to one Zeeman branch. The reference Python evaluates all
six beams and three sublevels. The independent Julia calculation reuses
the validated 3D Gaussian field and evaluates the axially reduced rate.
It maps the field sign to the archive's helicity convention and uses the
same 10 µm forward difference to match the MOT gradient. Scalar and
tensor shifts, conservative forces, and auxiliary scattering do not
enter this force comparison. [Zenodo source](https://zenodo.org/records/18776108)

For red detuning the two axial rates are equal when
\(v_z=g_J\mu_B B_z(z)/(\hbar k_c)\) in the archive's sign convention.
This yields a curved OOT zero contour and a straight MOT contour.
The script checks both against zero contours found numerically in
the Python force. The residual maps use physical m/s² and a separate
colorbar. A common ±4 color scale in units of \(10^3\ \mathrm{m/s^2}\)
applies to the two acceleration columns.

## Reproduce

The archive ships a rendered Fig. 2 and the calculation code.
The reference CSVs here were evaluated from its field and force
functions. Only those function definitions are loaded by the Python
script. The Julia script reads the resulting CSVs and never calls
the trajectory or capture functions.

\`\`\`sh
python3 archive_reference.py "/path/to/Data Upload.zip" .
julia compare.jl
\`\`\`

Numerical results are in comparison.txt, comparison_map.csv and
comparison_zero.csv. Coordinates and units are recorded in the CSV
headers. The maximum acceleration residual is \(6.65\times10^{-5}\)
m/s² in either map. The dominant difference is the archive's rounded
\(\hbar\). Matching that normalization leaves maximum residuals of
\(2.83\times10^{-6}\) (OOT) and \(4.39\times10^{-6}\) m/s² (MOT).
