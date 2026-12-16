# Scope of the comparison

17 December 2026. We compare statements for two-dimensional incompressible plane Couette flow, no slip, full gap and wall-speed difference as units. The periodic problem has periodic pressure and permits an arbitrary perturbation flux. The question is global stability for disturbances of any size, uniformly in **every** positive streamwise period. The [paper](manuscript/paper.pdf) also treats the infinite strip.

## From energy to global stability

[Orr's energy method](https://www.jstor.org/stable/20490591) provides the natural comparator. Section 3 derives a scalar boundary determinant, proves uniqueness of the minimizing positive frequency and brackets the unrestricted energy threshold between 177.21418680183 and 177.21418680184 in these units. The new decay estimate extends through 202 with a common rate. At 202 the interval of frequencies admitting initial energy growth has width greater than three.

[Goulart and Chernyshenko](https://doi.org/10.1016/j.physd.2011.12.008) developed polynomial Lyapunov functions using finite coordinates and an infinite remainder. [Fuentes's programme report](https://gfd.whoi.edu/wp-content/uploads/sites/18/2021/11/4-Fuentes_Final_Final.pdf), dated January 2018, presents a numerical bound of 200 below period 2.28 in Section 4 and Figure 4.2. Appendix E describes the precision and verification issue. The prediction for that period range predates this work.

[Fuentes, Goluskin and Chernyshenko](https://doi.org/10.1103/PhysRevLett.128.204502) obtained improvements at computed parameter pairs. [Darrow, Carlson and Goluskin](https://doi.org/10.1017/jfm.2026.12417) cover Reynolds intervals at the periods marked in their Figure 4, including a published example of 201.0 at 1.659. We use the journal version for this comparison. These papers identify the role of modes which gain energy.

The author's companion manuscript addresses fixed periods. The present theorem removes the restriction on period. Its proof and numerical inputs stand alone.

## Fixed-period claims

[Zhang's deposit](https://doi.org/10.5281/zenodo.24031059) and the [aiXiv problem page](https://aixiv.online/problems/global-stability-of-plane-couette-flow-beyond-energy-stability-threshold) report approximately 197.6390650 at period 1.659. [Left to Solve](https://lefttosolve.com/physics/p/couette-2d-global-stability-reynolds) specifies that exact period. [Submission 297779](https://github.com/lefttosolve2/open-math-agents/pull/297779) reports 522 there and was open at the comparison date. These are statements of scope. Neither claim is used in the proof.

## Infinite channels

[Chen, Li and Miao](https://doi.org/10.1112/jlms.70440) analyse long waves and a nonlinear transition threshold on the infinite channel, with viscosity-dependent conditions on initial size. The present result allows arbitrary initial size over a specified Reynolds range. Uniformly local energy solutions in a strip were studied by [Zelik](https://doi.org/10.1017/S0017089507003849) and in the [correction by Anthony and Zelik](https://doi.org/10.3934/cpaa.2014.13.1361). Appendix A gives a self-contained localization argument for exponential return to the moving-wall shear at prescribed zero perturbation flux.

This is a bounded comparison. We make no claim of exhaustive priority or a Reynolds-number record.
