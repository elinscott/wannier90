# Methodology

`wannier90` computes maximally-localised Wannier functions (MLWF)
following the method of Marzari and Vanderbilt (MV) [@marzari-prb97].
For entangled energy bands, the method of Souza, Marzari and Vanderbilt
(SMV) [@souza-prb01] is used. We introduce briefly the methods and key
definitions here, but full details can be found in the original papers
and in Ref. [@mostofi-cpc08].

First-principles codes typically solve the electronic structure of
periodic materials in terms of Bloch states, $\psi_{n{\bf k}}$. These
extended states are characterised by a band index $n$ and crystal
momentum ${\bf k}$. An alternative representation can be given in terms
of spatially localised functions known as Wannier functions (WF). The WF
centred on a lattice site ${\bf R}$, $w_{n{\bf R}}({\bf r})$, is written
in terms of the set of Bloch states as

$$
\begin{equation}
w_{n{\bf R}}({\bf r})=\frac{V}{(2\pi)^3}\int_{\mathrm{BZ}}
\left[\sum_{m} U^{({\bf k})}_{mn} \psi_{m{\bf k}}({\bf
    r})\right]e^{-\mathrm{i}{\bf k}.{\bf R}} \:\mathrm{d}{\bf k} \ ,
\end{equation}
$$

where $V$ is the unit cell volume, the integral is over the Brillouin
zone (BZ), and $\mathbf{U}^{(\mathbf{k})}$ is a unitary matrix that
mixes the Bloch states at each ${\bf k}$. $\mathbf{U}^{(\mathbf{k})}$ is
not uniquely defined and different choices will lead to WF with varying
spatial localisations. We define the spread $\Omega$ of the WF as

$$
\begin{equation}
\Omega=\sum_n \left[\langle w_{n{\bf 0}}({\bf r})| r^2 | w_{n{\bf
      0}}({\bf r}) \rangle - | \langle w_{n{\bf 0}}({\bf r})| {\bf r}
      | w_{n{\bf 0}}({\bf r}) \rangle |^2 \right].
\end{equation}
$$

The total spread
can be decomposed into a gauge invariant term $\Omega_{\rm I}$ plus a
term ${\tilde \Omega}$ that is dependent on the gauge choice
$\mathbf{U}^{(\mathbf{k})}$. ${\tilde \Omega}$ can be further divided
into terms diagonal and off-diagonal in the WF basis, $\Omega_{\rm D}$
and $\Omega_{\rm OD}$,

$$
\begin{equation}
\Omega=\Omega_{\rm I}+{\tilde \Omega}=\Omega_{\rm I}+\Omega_{\rm
  D}+\Omega_{\rm OD}
\end{equation}
$$

where

$$
\begin{equation}
\Omega_{{\rm I}}=\sum_n \left[\langle w_{n{\bf 0}}({\bf r})| r^2 | w_{n{\bf
      0}}({\bf r}) \rangle - \sum_{{\bf R}m} \left| \langle w_{m{\bf
      R}}({\bf r})| {\bf r} | w_{n{\bf 0}}({\bf r}) \rangle \right| ^2
      \right]
\end{equation}
$$

$$
\begin{equation}
\Omega_{\rm D}=\sum_n \sum_{{\bf R}\neq{\bf 0}} |\langle w_{n{\bf
    R}}({\bf r})| {\bf r} | w_{n{\bf 0}}({\bf r}) \rangle|^2
\end{equation}
$$

$$
\begin{equation}
\Omega_{\rm OD}=\sum_{m\neq n} \sum_{{\bf R}} |\langle w_{m{\bf R}}({\bf
  r})| {\bf r} | w_{n{\bf 0}}({\bf r}) \rangle |^2
\end{equation}
$$

The MV method
minimises the gauge dependent spread $\tilde{\Omega}$ with respect to the
set of $\mathbf{U}^{(\mathbf{k})}$ to obtain MLWF.

`wannier90` requires two ingredients from an initial electronic
structure calculation.

1. The overlaps between the cell periodic part of the Bloch states
    $|u_{n{\bf k}}\rangle$

    $$
    \begin{equation}
    \label{eq:overlap-matrix}
    M_{mn}^{(\bf{k,b})}=\langle u_{m{\bf k}}|u_{n{\bf k}+{\bf b}}\rangle,
    \end{equation}
    $$

    where the vectors ${\bf b}$, which connect a given k-point with its
    neighbours, are determined by `wannier90` according to the
    prescription outlined in Ref. [@marzari-prb97].

2. As a starting guess the projection of the Bloch states
    $|\psi_{n\bf{k}}\rangle$ onto trial localised orbitals
    $|g_{n}\rangle$

    $$
    \begin{equation}
    A_{mn}^{(\bf{k})}=\langle \psi_{m{\bf k}}|g_{n}\rangle,
    \end{equation}
    $$

Note that $\mathbf{M}^{(\mathbf{k},\mathbf{b})}$,
$\mathbf{A}^{(\mathbf{k})}$ and $\mathbf{U}^{(\mathbf{k})}$ are all small,
$N \times N$ matrices (see the following note) that are independent of the basis
set used to obtain the original Bloch states.

!!! note
    Technically, this is true for the case of an isolated group of $N$
    bands from which we obtain $N$ MLWF. When using the disentanglement
    procedure of Ref. [@souza-prb01], $\mathbf{A}^{(\mathbf{k})}$, for
    example, is a rectangular matrix. See
    Section [Entangled Energy Bands](#entangled-energy-bands).

To date, `wannier90` has been used in combination with electronic codes
based on plane-waves and pseudopotentials (norm-conserving and
ultrasoft [@vanderbilt-prb90]) as well as mixed basis set techniques
such as FLAPW [@posternak-prb02].

## Entangled Energy Bands

The above description is sufficient to obtain MLWF for an isolated set
of bands, such as the valence states in an insulator. In order to obtain
MLWF for entangled energy bands we use the "disentanglement" procedure
introduced in Ref. [@souza-prb01].

We define an energy window (the "outer window"). At a given k-point
$\bf{k}$, $N^{({\bf k})}_{{\rm win}}$ states lie within this energy
window. We obtain a set of $N$ Bloch states by performing a unitary
transformation amongst the Bloch states which fall within the energy
window at each k-point:

$$
\begin{equation}
| u_{n{\bf k}}^{{\rm opt}}\rangle = \sum_{m\in N^{({\bf k})}_{{\rm win}}}
U^{{\rm dis}({\bf k})}_{mn} | u_{m{\bf k}}\rangle
\end{equation}
$$

where
$\bf{U}^{{\rm dis}({\bf k})}$ is a rectangular
$N^{({\bf k})}_{{\rm win}} \times N$ matrix (see the following note). The set of
$\bf{U}^{{\rm dis}({\bf k})}$ are obtained by minimising the gauge
invariant spread $\Omega_{{\rm I}}$ within the outer energy window. The
MV procedure can then be used to minimise $\tilde{\Omega}$ and hence
obtain MLWF for this optimal subspace.

!!! note
    As ${\bf U}^{{\rm dis}({\bf k})}$ is a rectangular matrix this is
    a unitary operation in the sense that $({\bf U}^{{\rm
     dis}({\bf k})})^{\dagger}{\bf U}^{{\rm dis}({\bf k})}={\bf 1}_N$.

It should be noted that the energy bands of this optimal subspace may
not correspond to any of the original energy bands (due to mixing
between states). In order to preserve exactly the properties of a system
in a given energy range (e.g., around the Fermi level) we introduce a
second energy window. States lying within this inner, or "frozen",
energy window are included unchanged in the optimal subspace.

## Dually Localised Wannier Functions

Setting `dlwf_gamma` $= \gamma > 0$ replaces the spread by a functional
that also penalises the spread of each Wannier function in energy,
giving Wannier functions localised both in space and in energy (dually
localised Wannier functions, DLWFs) [@mahler-prb25]:

$$
\begin{equation}
F = (1-\gamma)\,\Omega + \gamma\,\Xi, \qquad
\Xi = \sum_n \left[ \langle w_{n\mathbf{0}}|\hat{h}^2|w_{n\mathbf{0}}\rangle
- \langle w_{n\mathbf{0}}|\hat{h}|w_{n\mathbf{0}}\rangle^2 \right],
\end{equation}
$$

with $\Omega$ in Å$^2$ and $\Xi$ in eV$^2$, added without a conversion
constant as in Ref. [@mahler-prb25]. $\gamma = 0$ gives MLWFs. The
Hamiltonian $\hat{h}$ is restricted to the space spanned by the Wannier
functions: its matrix at each k-point is
$H^{(\mathbf{k})} = \mathbf{U}^{(\mathbf{k})\dagger}
\mathbf{H}_0^{(\mathbf{k})} \mathbf{U}^{(\mathbf{k})}$, where
$\mathbf{H}_0^{(\mathbf{k})}$ is diagonal with the eigenvalues of
`seedname.eig` or, after disentanglement, the outer-window eigenvalues
rotated by $\mathbf{U}^{\mathrm{dis}(\mathbf{k})}$. Then

$$
\begin{equation}
\bar{\varepsilon}_n = \frac{1}{N}\sum_{\mathbf{k}} H^{(\mathbf{k})}_{nn},
\qquad
\Xi = \frac{1}{N}\sum_{\mathbf{k}} \mathrm{Tr}\,[\mathbf{H}_0^{(\mathbf{k})}]^2
- \sum_n \bar{\varepsilon}_n^2 ,
\end{equation}
$$

so that, like $\Omega$, $\Xi$ splits into a gauge-invariant part and a
part $-\sum_n \bar{\varepsilon}_n^2$ that is minimised. The energy
centres $\bar{\varepsilon}_n$ equal the diagonal elements
$H_{nn}(\mathbf{R}=\mathbf{0})$ of the Wannier-gauge Hamiltonian. For
$\mathbf{U}^{(\mathbf{k})} \to \mathbf{U}^{(\mathbf{k})}
(1 + \mathrm{d}\mathbf{W}^{(\mathbf{k})})$ with antihermitian
$\mathrm{d}\mathbf{W}^{(\mathbf{k})}$,
$\mathrm{d}\Xi = -\sum_{\mathbf{k}} \mathrm{Re}\,\mathrm{Tr}\,
[\mathbf{G}^{(\mathbf{k})\dagger}\, \mathrm{d}\mathbf{W}^{(\mathbf{k})}]$
with (Eq. 22 of Ref. [@mahler-prb25])

$$
\begin{equation}
G^{(\mathbf{k})}_{mn} = -\frac{2}{N}\left(\bar{\varepsilon}_m -
\bar{\varepsilon}_n\right) H^{(\mathbf{k})}_{mn} ,
\end{equation}
$$

the same convention as for the gradient of $\Omega$, with which it is
combined with the weights $1-\gamma$ and $\gamma$. The sign and
normalisation are checked against finite differences by the test
`testw90_dlwf_gradient`.

The same minimisers follow from a single weight,
$\Omega + \lambda\,\Xi$ with $\lambda = \gamma/(1-\gamma)$
Å$^2$/eV$^2$ ($\lambda = 0.9126$ for $\gamma = 0.47714$). The
orbitalets of the localized orbital scaling correction (LOSC2)
[@su-jpcl20] minimise $(1-\gamma')\,\Omega + \gamma' C\,\Xi$ in
atomic units, with $C = 1000$ bohr$^2$/Ha$^2$; converted to Å and eV
this is

$$
\begin{equation}
\frac{\gamma}{1-\gamma} = \frac{\gamma'\,C}{1-\gamma'}
\left(\frac{a_0}{E_{\rm h}}\right)^2 , \qquad
\frac{a_0}{E_{\rm h}} = 0.0194469~\text{Å/eV},
\end{equation}
$$

The value $\gamma = 0.47714$ used for DLWFs in
Refs. [@mahler-prb25; @mahler-prb22] corresponds to $\gamma' = 0.707$
(derived here by inverting the conversion, not taken from
Ref. [@su-jpcl20]). For $\gamma \to 1$ with a single
k-point and no disentanglement the DLWFs tend to the Kohn-Sham states.

The original implementation of DLWFs, on which this one is based, was
written by Aaron Mahler in the group of Weitao Yang
(github.com/mtesseracted/wannier90, branch `costSE`). Ref. [@mahler-prb25]
minimises $F$ with Polak-Ribière conjugate gradients and a tuned step
length; here the standard `wannier90` minimiser is used, so converged
DLWFs should agree but the number of iterations differs.
