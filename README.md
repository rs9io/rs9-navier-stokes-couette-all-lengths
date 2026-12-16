# Proof that 2D Navier–Stokes Couette flow calms down at every channel length through Reynolds 202

Dale Richards-Smith · RS9 Systems · [rs9.com.au](https://rs9.com.au) · lab@rs9.com.au

**DOI:** [10.5281/zenodo.25309631](https://doi.org/10.5281/zenodo.25309631)

[Read the paper](manuscript/paper.pdf) · [Check the proof](VERIFICATION.md) · [Compare earlier work](PRIORITY.md)

Two plates slide past one another. Even in a fluid that will eventually settle back into a smooth shear, some waves can draw energy from the plates and grow at first. A longer channel admits more of those waves. We prove that **all finite-energy disturbances die away at every repeat distance** in the two-dimensional problem below. The same estimate holds in an infinite channel where the pattern need never repeat.

## The result

The fluid sticks to both walls. Use the full gap and the difference in plate speeds as units. At every fixed Reynolds number $0<\mathrm{Re}\le202$, the change $u$ from the steady linear velocity profile satisfies

$$\|u(t)\|_2\le 3e^{-(t-s)/20000}\|u(s)\|_2,\qquad 0\le s\le t.$$

This is a proved upper bound on the velocity norm. Initial size, repeat length and position of the disturbance have no effect on the constants.

| Domain | Pressure and flux | Data |
|---|---|---|
| Any streamwise period $L>0$ | Periodic pressure, unrestricted perturbation flux | Finite energy per period |
| Infinite strip | Zero perturbation flux follows from finite energy | Finite total perturbation energy |
| Infinite strip with prescribed zero perturbation flux | The flux condition determines the driving pressure | Uniformly bounded energy on every two-gap segment, even with infinite total energy |

The first two rows use the displayed estimate. For the last row define $\|u\|_b$ as the largest local velocity norm, taking the supremum over all such segments. The bound is $C_\nu(\|u(s)\|_b+\|u(s)\|_b^2)e^{-(t-s)/20000}$ with a viscosity-dependent constant. This also rules out a nonzero disturbance that has stayed uniformly bounded in this norm for the entire past.

## Why length matters

At suitable lengths, disturbance energy can increase initially as soon as the Reynolds number exceeds a threshold near 177.21419. At Reynolds 202 every period longer than about 1.126 channel heights admits initial growth. At periods $2\pi$ and $4\pi$, respectively three and seven positive wavenumbers can grow. [Figure 1](manuscript/figures/frequencies.pdf) shows the permitted waves.

We prove a lower bound on how much a continuous decreasing measure of the disturbance must see if it uses energy, the mean flow and linear measurements. The required number of real measurements grows in proportion to the length. Our measure uses three fields of position, resolving more waves automatically as the channel grows. The same finite set of proof data works for every length.

The results concern two-dimensional plane Couette flow. Stability at every Reynolds number, three-dimensional disturbances and channels with inlet and outlet boundaries are outside these conclusions.

## Verify locally

After installing [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/), run the following command from this folder.

```sh
python -I -B replay.py
```

The [verification guide](VERIFICATION.md) gives a clean installation and explains how to interpret the output. The numerical proof uses integer and rational arithmetic. The manuscript proves the analytic reductions, the treatment of infinitely many omitted modes and the consequences for solutions.
