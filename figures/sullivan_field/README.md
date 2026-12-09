# Sullivan auxiliary-field benchmark

The benchmark evaluates the \(^{174}\mathrm{Yb}\) \(6s6p\,{}^1P_1\) fictitious
field from four auxiliary quad beams. It uses only the near-resonant
\(6s6p\,{}^1P_1\rightarrow6s7s\,{}^1S_0\) line from the authors' atomic data.
The APS abstract and bibliographic record were accessible. The publisher
denied access to the article text and supplemental derivations. The
geometry and numerical cross-checks use the authors' Zenodo source for
Figs. 2 and 3 and the supplied Eq. (3) gradient form. The archive contains
Figs. 2–4, so the 3D arrow plot reconstructs the field without a direct
visual comparison with Fig. 1(e). [APS article](https://journals.aps.org/pra/abstract/10.1103/hb72-ym3s) · [APS supplement](https://link.aps.org/supplemental/10.1103/hb72-ym3s) · [Source and data](https://zenodo.org/records/18776108)

## Geometry and optical modes

The benchmark follows the displaced-Gaussian implementation in
figure_2_OOT_force_phase_space.py. The relevant functions are
make_shift_beams, get_shift_field, get_single_shift_beam, and shift_B.
The lightweight trajectory implementation elsewhere in the archive
uses a polynomial polarization profile. [Source archive](https://zenodo.org/records/18776108)

At azimuth \(\phi\), the right-handed local frame is
\(\hat{k}=(s\cos\phi,s\sin\phi,c)\),
\(\hat{u}=(c\cos\phi,c\sin\phi,-s)\), and
\(\hat{v}=(-\sin\phi,\cos\phi,0)\), where \(s=\sin45^\circ\)
and \(c=\cos45^\circ\).
The two Gaussian axes pass through \(\pm5.00\,\mathrm{mm}\,\hat{u}\).
Their 10.0 mm separation and 10.0 mm \(1/e^2\) intensity waist are
measured perpendicular to propagation.

| Azimuth | Propagation vector | Positive displacement vector |
|---|---|---|
| 0° | \((1,0,1)/\sqrt2\) | \(5.00(1,0,-1)/\sqrt2\) mm |
| 90° | \((0,1,1)/\sqrt2\) | \(5.00(0,1,-1)/\sqrt2\) mm |
| 180° | \((-1,0,1)/\sqrt2\) | \(5.00(-1,0,-1)/\sqrt2\) mm |
| 270° | \((0,-1,1)/\sqrt2\) | \(5.00(0,-1,-1)/\sqrt2\) mm |

In the \(e^{-i\omega t}\) convention, the positive lobe carries blue
\((\hat{u}+i\hat{v})/\sqrt2\) and red
\((\hat{u}-i\hat{v})/\sqrt2\). The negative lobe exchanges them.
The four quads add incoherently and the red–blue beat averages out.
Same-frequency lobes within each quad have opposite circular Jones
vectors and zero vector cross term. The 2 W total consists of 16 modes
of 0.125 W each, 0.250 W per spatial lobe, and 0.500 W per quad.
Peak intensity per mode is 796 W/m². [Source archive](https://zenodo.org/records/18776108)

The archived term energies give a vacuum resonance at 1077.304343 nm.
With \(\Gamma_s=3.00\times10^7\,\mathrm{s^{-1}}\), the angular detuning is
\(\pm3.00\times10^8\,\mathrm{rad/s}\), or \(\pm47.7465\,\mathrm{MHz}\).
The red and blue wavelengths are 1077.304528 nm and 1077.304158 nm.
The benchmark uses the line strength and recorded \(g_J=1.035\)
from ytterbium.py. [Source archive](https://zenodo.org/records/18776108)

## Field and gradient

The benchmark reuses the OOT Gaussian intensity and vector polarizability
calculation. With \(\mathbf A=\sqrt I\,\epsilon\) for a mode of intensity \(I\)
and Jones vector \(\epsilon\), the signed field in SI is

$$
\mathbf B = \frac{\alpha_v}{4c\epsilon_0\mu_B g_J J}
                   i\mathbf A^*\times\mathbf A.
$$

The single-line calculation gives \(\alpha_v=-1.4020845\times10^{-32}\)
SI on the red side and \(+1.4020848\times10^{-32}\) SI on the blue side.
For the blue \((\hat{u}+i\hat{v})/\sqrt2\) mode, absorption couples
\(m_J=-1\rightarrow0\). The blue-detuned Stark shift raises \(m_J=-1\),
so the equivalent Zeeman coefficient along \(\hat{k}\) is negative.
The opposite-helicity red mode lowers \(m_J=+1\) and adds to the same field.

Write \(a=d/2\) for the positive lobe displacement and \(B_L\) for the
signed peak coefficient of its two colors. The two lobe envelopes have
a difference derivative \(8a e^{-2a^2/w^2}/w^2\) at the origin.
Summing \(\hat{k}\otimes\hat{u}\) over the four azimuths yields
\(\sin(2\theta)\operatorname{diag}(1,1,-2)\). The analytical gradient
follows by multiplying these expressions by \(B_L\).

| Result | \(G_{xx}\) (G/cm) | \(G_{yy}\) (G/cm) | \(G_{zz}\) (G/cm) |
|---|---:|---:|---:|
| Independent SI calculation, 2 W and physical Stark sign | −5.312143 | −5.312143 | +10.624286 |
| Archived Fig. 2 code, original 2.00711 W setting | +5.331028 | +5.331028 | −10.662057 |
| Archived Fig. 2 code, rescaled to 2 W | +5.312143 | +5.312143 | −10.624286 |
| Archived Fig. 3 axial formula, 2 W | — | — | +10.996129 |

The Fig. 2 helper uses \(iE\times E^*\) and a positive blue-side
coefficient, so its field sign is opposite to the benchmark's
\(m_J\)-resolved Stark sign. The magnitudes agree at equal power.
The Fig. 3 axial formula divides by \(\mu_B\), yielding 11.0 G/cm after
rounding. Dividing by \(g_J\mu_B\) gives 10.624 G/cm, 3.42% below the
rounded benchmark. Thus the 11 G/cm refers to the **axial** gradient
magnitude \(2|\beta|\). A consistent angular-frequency convention for
\(\Gamma_s\) and \(\Delta\) accounts for the \(2\pi\) conversion.
[Source archive](https://zenodo.org/records/18776108)

The numerical gradient uses 1 µm central differences and agrees with
the analytical matrix to \(6.7\times10^{-9}\) relative error. The field
vanishes at the origin to numerical precision. The maximum off-diagonal
gradient is \(4.9\times10^{-16}\) G/cm. Against the gradient-matched ideal
quadrupole, RMS relative vector deviations over sampled spheres of radii
1, 2, 5 and 10 mm are 0.84%, 3.31%, 18.6% and 53.1%, respectively.
