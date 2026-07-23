# Theoretical background

## Introduction: the cost of freedom

Parametric Time Warping (PTW), introduced by Eilers, is one of the most elegant approaches to chromatographic alignment [1]. Its central idea is simple: instead of estimating an arbitrary temporal deformation, the warping function is represented by a low-degree polynomial whose coefficients are iteratively optimized to minimize the alignment error.

This polynomial representation gives PTW several important properties. It keeps the number of unknowns small, produces smooth warping functions and restricts the optimization to a limited family of temporal deformations.

The starting point of this document is therefore the following question:

> **What happens if the polynomial constraint is removed?**

Removing the polynomial model allows the warp to become much more flexible. This is attractive because chromatographic misalignment is not always well described by a low-degree polynomial. Local distortions may require a more flexible, non-parametric correction.

However, this additional freedom also creates a problem. A free warp has many more degrees of freedom than a polynomial warp. If it is optimized without sufficient structure, it may produce unstable, irregular or chromatographically implausible solutions.

This is the main motivation for SignalAlign: to make non-parametric time warping usable in practice.

> **NPTW provides the flexibility required for local alignment, but it needs a plausible initialization, explicit regularization, geometric safeguards, cohort-level control of flexibility and final sample-level validation to behave reliably.**

SignalAlign recovers the structure lost by freeing the warp through several complementary mechanisms:

```text
Affine prewarp:
    Provides a robust global initialization.

NPTW refinement:
    Estimates smooth local corrections around that initialization.

Curvature regularization:
    Controls the flexibility of the non-parametric warp.

Cohort-wide λ2 selection:
    Determines how much local flexibility the dataset can support.

Geometric safeguards:
    Reject implausible global mappings and protect the initialization.

Final validation and identity competition:
    Decide which sample-level solution should become Final.
```

The purpose of this document is to explain why these components are needed. The argument begins with PTW, examines what is lost when the polynomial model is removed, and then shows how SignalAlign restores the missing structure.

## Parametric Time Warping

### The original formulation

PTW formulates chromatographic alignment as an optimization problem. A measured chromatogram is aligned to a reference chromatogram by estimating a warping function that corrects temporal shifts between them.

The key assumption is that the warping function belongs to a low-dimensional polynomial family. Instead of estimating the warp independently at every time point, PTW estimates only a small number of polynomial coefficients.

This has important consequences. The optimization problem remains compact, the estimated warp is intrinsically smooth, and the family of admissible deformations is limited. These properties make PTW stable and interpretable.

From this perspective, the polynomial is not merely a convenient mathematical representation. It is also a structural constraint on the alignment problem.

![Parametric Time Warping as constrained optimization](theoretical_background/figure1.png)

<p style="font-size: 0.9em;">
<strong>Figure 1. Parametric Time Warping as constrained optimization.</strong>
<em>PTW estimates a small number of polynomial coefficients. The polynomial model provides a compact representation of the warp and constrains the space in which the optimization evolves.</em>
</p>

### Mathematical formulation

Let $$\mathbf y$$ be a sample chromatogram and $$\mathbf x$$ the selected reference.

PTW represents the warping function by a polynomial of degree $$K$$:

$$
w(t)=\sum_{k=0}^{K} a_k t^k,
$$

where the coefficient vector

$$
\mathbf a=(a_0,\ldots,a_K)^T
$$

defines the temporal deformation applied to the reference chromatogram.

The alignment problem can then be written as

$$
\hat{\mathbf a}
=
\arg\min_{\mathbf a}
\left\|
\mathbf y-
\mathbf x\!\left(\mathbf w(\mathbf a)\right)
\right\|_2^2.
$$

Because the reference chromatogram is evaluated at warped temporal positions, the problem is nonlinear. PTW solves it iteratively by linearizing the warped reference around the current estimate.

Let $$\tilde w(t)$$ be the current warp and let $$\Delta w(t)$$ be a small correction. A first-order Taylor expansion gives

$$
x\!\left(\tilde w(t)+\Delta w(t)\right)
\approx
x\!\left(\tilde w(t)\right)
+
x'\!\left(\tilde w(t)\right)\Delta w(t).
$$

In PTW, the correction is also constrained to be polynomial:

$$
\Delta w(t)
=
\sum_{k=0}^{K}\Delta a_k t^k.
$$

Substitution gives

$$
x\!\left(\tilde w(t)+\Delta w(t)\right)
\approx
x\!\left(\tilde w(t)\right)
+
\sum_{k=0}^{K}
\Delta a_k\,
x'\!\left(\tilde w(t)\right)t^k.
$$

The local problem therefore becomes a linear least-squares problem for the coefficient corrections:

$$
\Delta\hat{\mathbf a}
=
\arg\min_{\Delta\mathbf a}
\left\|
\mathbf r-
\mathbf J_{\mathbf a}\Delta\mathbf a
\right\|_2^2,
$$

where

$$
\mathbf r
=
\mathbf y-
\mathbf x\!\left(\mathbf w(\tilde{\mathbf a})\right)
$$

is the current residual and $$\mathbf J_{\mathbf a}$$ is the Jacobian of the warped reference with respect to the polynomial coefficients.

After solving this problem, the coefficients are updated:

$$
\mathbf a
\leftarrow
\mathbf a+\Delta\mathbf a.
$$

The process is repeated until convergence.

The important point is that every update remains inside the polynomial family. This low-dimensional restriction is what gives PTW much of its stability.

## Why a free warp is not enough

### Removing the polynomial constraint

If the polynomial constraint is removed, the warp no longer has to be described by a small number of coefficients. It can instead be estimated directly as a vector:

$$
\mathbf w=(w_1,\ldots,w_m)^T.
$$

This makes it possible to represent local corrections that a low-degree polynomial cannot describe.

However, it also changes the nature of the optimization problem.

In PTW, the algorithm searches in a small parameter space. In NPTW, the algorithm estimates one warp value for every temporal position. The number of unknowns increases dramatically, and the space of possible solutions becomes much larger.

Simply replacing the polynomial warp with a free vector is therefore not sufficient. The additional flexibility must be controlled.

### What is lost

The polynomial model provides several useful properties automatically:

```text
A compact representation of the warp.
A low-dimensional optimization problem.
Intrinsic smoothness.
A restricted family of temporal shapes.
A relatively interpretable deformation model.
```

When the polynomial model is removed, none of these properties is guaranteed. A free warp can follow local discrepancies more closely, but it can also follow noise, react to chemically unrelated signal differences, develop excessive curvature or converge to a poor solution when initialized badly.

This is the central trade-off:

> **NPTW provides local flexibility, but the missing structure must be introduced elsewhere.**

![What is lost when the polynomial model is removed](theoretical_background/figure2.png)

<p style="font-size: 0.9em;">
<strong>Figure 2. What is lost when the polynomial model is removed.</strong>
<em>Removing the polynomial model increases flexibility, but also removes structural properties that were implicitly supplied by the parametric representation.</em>
</p>

## How SignalAlign recovers the missing structure

SignalAlign does not apply NPTW directly to the Raw chromatograms as an isolated algorithm. NPTW is embedded in a structured workflow that answers five practical questions:

```text
Where should NPTW start?
How much local freedom should it have?
Which global deformations are plausible?
Should every NPTW candidate be accepted?
Can a safer initialization rescue a difficult sample?
```

Each question is addressed by a different component of the method.

![How SignalAlign recovers the missing structure](theoretical_background/figure3.png)

<p style="font-size: 0.9em;">
<strong>Figure 3. Recovering the structure lost by freeing the warp.</strong>
<em>Affine initialization, curvature regularization, cohort-wide λ2 selection, geometric safeguards, final validation and identity competition each address a different consequence of replacing a polynomial warp with a non-parametric one.</em>
</p>

### Where should NPTW start? Affine prewarping

NPTW is a local iterative method. It improves an existing estimate of the warp, but it should not be expected to solve large global shifts and stretches from an arbitrary starting point.

SignalAlign therefore begins with an affine prewarp. This stage estimates the dominant global deformation of each chromatogram and brings it closer to the reference before local refinement starts.

The affine stage is not intended to be the final alignment. Its role is to provide a plausible starting basin.

A useful affine initialization has two effects:

```text
It removes the dominant global shift and stretch.
It allows NPTW to focus on residual local misalignment.
```

An affine initialization does not need to be perfect. A near-identity initialization can still be useful when it is chromatographically plausible and places the optimization inside a basin from which NPTW can recover the remaining local distortion.

### How much freedom should NPTW have? Curvature regularization

Once the affine stage has provided a starting point, NPTW estimates a more flexible local correction.

This flexibility is controlled by penalizing the curvature of the warp. The second-difference penalty discourages unnecessary local bending while still allowing smooth non-parametric corrections.

The regularization parameter $$\lambda_2$$ controls the balance:

- small values allow greater local flexibility;
- large values impose stronger smoothness and preserve more of the affine geometry.

Thus, $$\lambda_2$$ determines how much of the residual misalignment is allowed to be explained by local temporal deformation.

### How much flexibility can the cohort support? Cohort-wide $$\lambda_2$$ selection

The appropriate amount of local flexibility depends on the dataset. SignalAlign therefore evaluates a configured grid of candidate $$\lambda_2$$ values on the complete cohort after the affine stage has been computed once.

The candidates are compared using fixed cohort activity ridges and paired sample-level geometric evidence. Statistically inferior candidates are removed and non-dominated candidates are retained.

When one candidate is uniquely supported, it is selected. When several candidates remain admissible, SignalAlign selects the largest one as a conservative default because it provides the strongest regularization among solutions that have not been shown to be inferior.

The full selection procedure is described in `lambda2_selection.md`.

### Which global deformations are plausible? Geometric safeguards

Regularization controls local curvature, but it does not by itself guarantee that the global initialization is chromatographically plausible.

SignalAlign therefore constrains the affine stage using:

- fixed reference anchors selected from cohort geometry;
- minimum anchor separation;
- data-driven slope bands;
- absolute slope limits;
- maximum anchor displacement;
- blockwise fit criteria;
- identity safety;
- rescue mechanisms for clearly inadequate initializations.

These safeguards define a plausible global context before NPTW begins.

### Should every NPTW candidate be accepted? Final validation

Even with a plausible initialization and an appropriate $$\lambda_2$$, the NPTW candidate is not automatically superior for every chromatogram.

SignalAlign compares the NPTW candidate with the affine-prewarped result. If the NPTW candidate is worse in both NRMSE and correlation beyond the internal tolerances, the affine result is retained.

This means that NPTW is treated as a candidate refinement, not as an automatically accepted endpoint.

Formal non-convergence and final acceptance are distinct concepts. A candidate may reach the iteration limit and still be retained if its final alignment is acceptable.

### Can a safer initialization rescue a difficult sample? Identity competition

Identity competition is applied once, after the global $$\lambda_2$$ has been selected.

For difficult samples, SignalAlign compares the selected solution with NPTW solutions started from safer identity-like alternatives. This can help when the original affine initialization is imperfect but the sample remains inside a useful alternative basin.

Identity competition is not part of global $$\lambda_2$$ selection. It is a final sample-level safety mechanism.

## Affine prewarp derivation

### Two fixed reference landmarks

Suppose the selected reference contains two fixed landmarks at temporal positions

$$
r_1<r_2.
$$

For a given sample, the corresponding landmarks are detected at

$$
s_1<s_2.
$$

SignalAlign seeks an affine warp

$$
w_{\mathrm{aff}}(t)=a t+b
$$

that maps the sample landmarks onto the fixed reference landmarks:

$$
w_{\mathrm{aff}}(s_1)=r_1,
$$

$$
w_{\mathrm{aff}}(s_2)=r_2.
$$

Substitution gives the two linear equations

$$
a s_1+b=r_1,
$$

$$
a s_2+b=r_2.
$$

Subtracting the first equation from the second gives

$$
a(s_2-s_1)=r_2-r_1,
$$

and therefore

$$
a=
\frac{r_2-r_1}{s_2-s_1}.
$$

The intercept follows from either landmark equation:

$$
b=r_1-a s_1.
$$

Equivalently,

$$
b=
\frac{r_1s_2-r_2s_1}{s_2-s_1}.
$$

The complete affine mapping is therefore

$$
w_{\mathrm{aff}}(t)
=
r_1+
\frac{r_2-r_1}{s_2-s_1}(t-s_1).
$$

### Interpretation of the affine parameters

The slope

$$
a=
\frac{r_2-r_1}{s_2-s_1}
$$

represents global temporal stretch or compression.

- $$a>1$$ expands the sample interval between the two landmarks;
- $$0<a<1$$ compresses it;
- $$a=1$$ preserves its length.

The intercept $$b$$ represents the global translation required after accounting for the slope.

Because the affine warp is determined by only two landmarks, anchor selection is critical. Incorrect correspondences can produce a geometrically valid affine transformation that is chromatographically wrong.

SignalAlign therefore does not select anchors from one sample in isolation. It evaluates candidate fixed reference pairs using a representative subset of the cohort, anchor consensus, affine fit, geometric plausibility and activity-ridge coherence.

The resulting affine warp is then used as the initial warp for NPTW.

## Mathematical formulation of NPTW

### Regularized objective

After affine prewarping, SignalAlign estimates a smooth local refinement by solving

$$
\hat{\mathbf w}
=
\arg\min_{\mathbf w}
\left[
\left\|
\mathbf y-\mathbf x(\mathbf w)
\right\|_2^2
+
\lambda_2
\left\|
D_2
\left(
\mathbf w-\mathbf w_{\mathrm{reg}}
\right)
\right\|_2^2
\right].
$$

The first term measures the discrepancy between the sample and the warped reference.

The second term penalizes curvature through the second-difference operator $$D_2$$.

The vector $$\mathbf w_{\mathrm{reg}}$$ is the regularization centre, and $$\lambda_2$$ determines the strength of the curvature penalty.

This is the mathematical core of the NPTW refinement. The remaining components of SignalAlign make this optimization reliable by providing its initialization, selecting its regularization level and validating its result.

### Initial warp and regularization centre

Two warps must be distinguished:

- `w0` is the initial warp from which the iterative optimization starts;
- `w0_reg` is the centre used by the curvature penalty.

In the standard pipeline:

- `w0` is the sample-specific affine warp;
- `w0_reg` is the identity index grid.

These roles are conceptually different. The initial warp determines the starting basin of the nonlinear optimization. The regularization centre defines the mathematical form of the curvature penalty.

For any affine warp,

$$
D_2\mathbf w_{\mathrm{aff}}=\mathbf 0.
$$

The identity warp is also affine, so

$$
D_2\mathbf w_{\mathrm{id}}=\mathbf 0.
$$

Consequently,

$$
D_2
\left(
\mathbf w-\mathbf w_{\mathrm{aff}}
\right)
=
D_2
\left(
\mathbf w-\mathbf w_{\mathrm{id}}
\right).
$$

Thus, for a pure second-difference penalty, centring the regularization on identity or on an affine warp gives the same curvature penalty. The distinction remains important because the optimization still starts from the affine warp.

### Iterative optimization

The objective is nonlinear because the reference chromatogram is evaluated at warped temporal positions.

At the current estimate $$\mathbf w$$, let $$\Delta\mathbf w$$ be the unknown correction. A first-order Taylor approximation gives

$$
\mathbf x(\mathbf w+\Delta\mathbf w)
\approx
\mathbf x(\mathbf w)
+
\mathbf J\Delta\mathbf w,
$$

where $$\mathbf J$$ is the Jacobian of the warped reference with respect to the warp vector.

Define the current residual as

$$
\mathbf r
=
\mathbf y-\mathbf x(\mathbf w).
$$

Substitution into the objective gives the local quadratic problem

$$
\Delta\hat{\mathbf w}
=
\arg\min_{\Delta\mathbf w}
\left[
\left\|
\mathbf r-\mathbf J\Delta\mathbf w
\right\|_2^2
+
\lambda_2
\left\|
D_2
\left(
\mathbf w+\Delta\mathbf w-\mathbf w_{\mathrm{reg}}
\right)
\right\|_2^2
\right].
$$

Setting the gradient with respect to $$\Delta\mathbf w$$ equal to zero gives

$$
\left(
\mathbf J^T\mathbf J
+
\lambda_2 D_2^T D_2
\right)
\Delta\mathbf w
=
\mathbf J^T\mathbf r
-
\lambda_2 D_2^T D_2
\left(
\mathbf w-\mathbf w_{\mathrm{reg}}
\right).
$$

After solving this linear system, the warp is updated:

$$
\mathbf w
\leftarrow
\mathbf w+\Delta\mathbf w.
$$

The procedure is repeated until the relative RMS change satisfies the convergence tolerance or the maximum number of iterations is reached.

### Numerical safeguards

The implementation adds several safeguards around the Gauss–Newton update:

- damped-step acceptance can reduce an update when the full step is not beneficial;
- the maximum pointwise step is limited;
- the final warp is repaired to enforce monotonicity;
- the warped signal is re-evaluated after repair;
- the candidate is compared with the affine result before acceptance.

These mechanisms do not change the underlying objective. They make its numerical solution safer.

### Relationship between PTW and NPTW

PTW and NPTW share the same local optimization logic:

1. evaluate the reference at the current warped positions;
2. linearize the warped reference;
3. solve a least-squares update;
4. update the warp;
5. repeat until convergence.

The difference lies in the parameterization of the update.

In PTW,

$$
\Delta w(t)
=
\sum_{k=0}^{K}\Delta a_k t^k,
$$

so only a small number of coefficient corrections are estimated.

In NPTW,

$$
\Delta\mathbf w
=
(\Delta w_1,\ldots,\Delta w_m)^T,
$$

so the full warp vector is updated. Curvature regularization is therefore needed to replace the smoothness that PTW obtained from its polynomial parameterization.

## Cohort-wide selection of $$\lambda_2$$

The candidate values of $$\lambda_2$$ are evaluated after the affine stage, using the same reference, fixed anchors and sample-specific affine initializations.

SignalAlign defines fixed activity ridges from the affine-prewarped cohort and evaluates corresponding regions for every candidate value.

The selector considers:

- candidate-sensitive sample outliers;
- upper-tail ridge offsets;
- worst regional offsets;
- early, middle and late regional agreement.

Paired statistical comparisons are used to remove candidates that are significantly inferior. Non-dominated candidates form the final admissible set.

If one value is uniquely supported, it is selected. If several remain, the largest admissible value is retained as the most strongly regularized solution not shown to be inferior.

The selected $$\lambda_2$$ is global for the cohort. Sample-specific safety is handled later by the affine acceptance gate and identity competition.

## Complete SignalAlign workflow

The current pipeline can be summarized as follows:

```text
Raw chromatograms
    ↓
Peak-supported reference and fixed-anchor selection
    ↓
Sample-specific constrained affine prewarp
    ↓
Cohort-wide sweep of candidate λ2 values
    ↓
Paired cohort-geometry selection
    ↓
NPTW with the selected λ2
    ↓
Affine acceptance gate
    ↓
Identity competition
    ↓
Final accepted alignment
```

![Structured use of NPTW in SignalAlign](theoretical_background/figure4.png)

<p style="font-size: 0.9em;">
<strong>Figure 4. Structured use of NPTW for chromatographic alignment.</strong>
<em>The affine prewarp provides the starting basin, cohort-wide λ2 selection controls local flexibility, curvature regularization constrains the non-parametric refinement, geometric safeguards restrict implausible global mappings, and final sample-level decisions determine the accepted alignment.</em>
</p>

## Conclusions

SignalAlign is not justified by NPTW alone, nor by affine prewarping alone. Its reliability comes from combining complementary mechanisms.

PTW is stable because the polynomial model strongly restricts the admissible warp, but this restriction can be too rigid when chromatographic misalignment contains local distortions.

NPTW provides the required local flexibility, but it creates a larger and less constrained optimization problem.

SignalAlign makes NPTW practical by:

- providing a plausible affine starting point;
- imposing curvature regularization;
- selecting the regularization level from cohort geometry;
- constraining the affine stage with chromatographic safeguards;
- rejecting local refinements that are worse than the affine solution;
- allowing identity-like alternatives to compete for difficult samples.

This is the cost of freedom: the additional flexibility of a non-parametric warp is useful only when the structure lost by removing the polynomial model is recovered elsewhere in the workflow.

## References

[1] Eilers, P. H. C. (2004). Parametric Time Warping. *Analytical Chemistry*, 76(2), 404–411. https://doi.org/10.1021/ac034800e
