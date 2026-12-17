---
title: "What Later Adopters Add to Matrix Completion"
author: |
  Shizhe Zhang\
  [shizhe\_zhang@berkeley.edu](mailto:shizhe_zhang@berkeley.edu)
date: "December 2026"
documentclass: article
fontsize: 12pt
geometry: "letterpaper,margin=0.98in"
colorlinks: true
linkcolor: teal
urlcolor: teal
numbersections: true
header-includes:
  - \usepackage{fancyhdr}
  - \usepackage{needspace}
  - \setlength{\headheight}{15pt}
  - \pagestyle{fancy}
  - \fancyhf{}
  - \fancyhead[L]{\small What Later Adopters Add to Matrix Completion}
  - \fancyhead[R]{\small Course report}
  - \fancyfoot[R]{\thepage}
  - \setlength{\parskip}{0.48em}
  - \setlength{\parindent}{0pt}
  - \linespread{1.10}
  - \usepackage{booktabs,caption,float}
  - \captionsetup{font=small,labelfont=bf}
  - \floatplacement{figure}{H}
  - \setlength{\emergencystretch}{2em}
  - \raggedbottom
  - \clubpenalty=10000
  - \widowpenalty=10000
---

**Abstract.** When a policy spreads in stages, later adopters continue to reveal untreated outcomes after early adopters have begun treatment. How much do these observations tell us about the early adopters' mean outcome in the absence of the policy, once both groups have adopted? In a panel with unit and time effects, any interaction rank bound compatible with the full untreated panel gives the same set of feasible means with or without the intervening observations. Yet these observations can determine whether the mean can be estimated consistently. In a Gaussian factor model, they reveal common time patterns that are weakly measured in the remaining data. We derive the resulting change in the minimax rate and give conditions under which nuclear-norm completion misses the mean for every positive penalty. In a prediction exercise with U.S. residential electricity data and artificial adoption dates, retaining the intervening observations lowers pooled root mean squared error by 2.5% at a common penalty. The gain varies across periods, and a direct rank-two estimate performs worse than nuclear-norm completion.

\clearpage

# Introduction

Suppose some school districts introduce a program in September, others wait until January, and a third group never adopts. In the spring, we want to know how the September districts would have fared without the program. For those districts we have a history of untreated outcomes through August. For the districts that never adopt we have the entire school year. What can we learn from the fall outcomes of the districts that wait until January?

The answer depends on how well we can measure the patterns that the districts share. Suppose, for instance, that local employment affects school attendance. The districts that never adopt may be relatively insensitive to changes in employment, and employment may have changed little before September. Learning how attendance responds to employment is then difficult even with a long record for the untreated districts. If employment varies considerably in the fall and the January districts respond strongly, their fall attendance can help us distinguish this pattern from other sources of variation. The September districts' earlier history still matters. We need it to learn how strongly *they* respond.

Athey et al. (2021) describe staggered adoption as a matrix completion problem. Each row records a unit's untreated outcomes, and each column corresponds to a date. From the date of adoption onward, the untreated outcome is missing. Ordering units by adoption date gives the staircase in Figure 1. The estimator of Athey et al. uses all the untreated observations, including those between adoption dates.

![The two panels differ only in the fall outcomes of the January districts (\(LI\)). In both, the target is the spring mean for the September districts (\(EF\)) under continued absence of the program.](figures/mask.pdf){width=100%}

We compare this staircase with the two *outer strips* of the panel. One strip covers every district before September. The other covers the districts that never adopt at every date. The strips overlap in the pre-September history of the never-treated districts. This overlap is the only place where the two strips directly measure the same units at the same dates.

Our first result concerns what one could infer if the untreated means were known exactly. Given a rank bound compatible with the staircase, every value of the spring mean consistent with the strips remains feasible when we add the fall observations. The result holds even when many different matrices agree with the observations. It depends on the location of the target. The September districts appear only in the first time window, and the spring outcomes appear only for the districts that never adopt.

With noisy observations, the strength of the signal in the overlap matters. We study a factor model in which both strips measure the common factors weakly where they meet. The fall observations allow us to estimate the factors separately from the two weak measurements. Over a range of signal strengths, the resulting estimate is uniformly consistent, while every procedure restricted to the strips has a worst-case error bounded away from zero.

An estimator can also lose information through the way it fits the observed data. Holding the entire staircase fixed, we derive an interval that contains every estimate of the target along the positive nuclear-norm penalty path. On a restricted class of panels, the true mean lies outside this interval by a fixed margin even as the panel grows.

We illustrate the size of the prediction gain by withholding known outcomes from a panel of U.S. residential electricity use. Adding two years of observations for the later states lowers pooled root mean squared error from 0.007775 to 0.007578 log units at the same penalty. In 2020–21 the error rises. The variation across periods is useful for interpreting the theory, which compares the best achievable worst-case errors over a specified class of panels.

## Related work

The school example brings together two ways of predicting untreated outcomes. In the synthetic control method of Abadie, Diamond, and Hainmueller (2010), a weighted average of comparison units reproduces the treated unit's pretreatment characteristics. In an interactive fixed effects model, common shocks affect each unit according to its factor loadings (Bai, 2009). Both approaches use the early districts' past to learn which other districts can stand in for them. Staggered adoption complicates that choice. The January districts can help us learn about the fall, yet by spring their own untreated outcomes are missing.

The pattern of missing outcomes determines which factors we can learn. Candès and Recht (2009) gave conditions for exact recovery by nuclear-norm minimization when observed entries are sampled uniformly at random. A policy rollout instead removes consecutive observations from the same rows. Cai, Cai, and Zhang (2016) studied a closely related design in which an entire rectangular block is missing. Their analysis of structured matrix completion shows how recovery depends on the parts of the singular vectors that remain observable. In Figure 1, keeping only the outer strips produces precisely this rectangular pattern.

Bai and Ng (2021) give the outer strips a useful interpretation. They estimate the time factors from units observed throughout the panel and the unit loadings from dates observed for everyone. The overlap aligns the two estimates so that they can be used together. The nuclear-norm estimator of Athey et al. (2021) fits the observed entries jointly, including the interior of the staircase. Comparing these procedures directly would change both the observations and the estimation method. We separate those changes by first varying the observation pattern and then holding the staircase fixed while studying the penalty.

The quantity to be recovered also matters. Wang (2022) characterizes uniqueness of an entire low-rank completion under staircase missingness. Yan and Wainwright (2024) derive error bounds for individual missing entries under staggered adoption. A cohort mean averages many such entries, and errors in those entries can move together. Bordino, Berrett, and Klopp (2026) study linear functionals directly in panels with multiple outcome layers. We focus on one outcome and one mean in the last window. For that mean we ask which values remain feasible after adding the intermediate observations and how precisely the data distinguish between nearby alternatives.

# Identification of the untreated mean

Let \(M_{it}\) denote the mean outcome for unit \(i\) at date \(t\) in the absence of treatment. We write \(E,L,H\) for the early, later and never-treated cohorts and \(P,I,F\) for the initial, intermediate and final windows. Our target is
\[
 \mu=\overline M_{EF}=\frac{1}{|E||F|}\sum_{i\in E}\sum_{t\in F}M_{it}. \tag{1}
\]
The corresponding average treatment effect is the early cohort's mean under treatment in \(F\) less \(\mu\). We condition on adoption dates and assume that observed untreated outcomes represent the relevant no-treatment regime. Anticipation of the policy or spillovers from treated districts could invalidate that interpretation.

We allow each unit to have its own level and each date to have its own effect. Common factors can affect units differently according to their loadings. We write
\[
 M=\eta\mathbf 1^\top+\mathbf 1\gamma^\top+L+Q,\qquad
 \operatorname{rank}(L)\le r,\quad \|Q\|_F\le\Delta.
\]
Here \(L\) denotes the interaction matrix when it appears in the model, and the later cohort when it appears in a block label. The bound \(\Delta\) limits systematic departures from low rank across the entire panel, including missing cells. We first set \(\Delta=0\) and treat the observed means as known.

## What the intermediate observations measure

Suppose the early districts average 30 before adoption and the never-treated districts move from 10 to 12. Adding the latter group's change to the former group's initial level gives a prediction of 32. In general this calculation gives
\[
 B=\overline M_{EP}+\overline M_{HF}-\overline M_{HP}.
\]
Under an additive model \(B=\mu\). With common factors, the prediction error depends on how differently the two groups respond to changes in the factors between \(P\) and \(F\).

The later districts give us a second comparison. Suppose their mean rises from 20 to 24 between \(P\) and \(I\), while the never-treated mean rises from 10 to 11. The difference in these changes is
\[
 D_{\rm mid}=(\overline M_{LI}-\overline M_{LP})
               -(\overline M_{HI}-\overline M_{HP})=3.
\]
The six observed block means now give us evidence of different responses to a common change. The difficulty is that this contrast involves a different cohort and a different pair of dates from the ones in our target.

We can see exactly how much of this contrast enters the additive least-squares prediction \(U\) based on all six blocks. Let \(n_H,n_L\) be the numbers of units in \(H,L\) and \(T_P,T_I\) the numbers of dates in \(P,I\). Then
\[
 U=B+\frac{n_L T_I}{(n_H+n_L)(T_P+T_I)}D_{\rm mid}. \tag{2}
\]
In a balanced panel the coefficient is \(1/4\), giving \(U=32.75\). Recovering the full mean still requires the interactions involving the missing outcomes.

To derive (2), consider weights that are constant within each observed block. Six block means and five independent additive effects leave one direction orthogonal to the additive model. The weights of \(D_{\rm mid}\) span this direction because they sum to zero within every cohort and time window. In cell coordinates their squared norm is \((n_H^{-1}+n_L^{-1})(T_P^{-1}+T_I^{-1})\). Their inner product with the weights of \(B\) is \(-1/(n_H T_P)\), since only \(HP\) enters both contrasts. Subtracting the projection of the weights of \(B\) onto this direction gives (2).

## Removing unit and time effects

For the general result, order \(K\ge3\) cohorts from never treated to earliest treated, and \(K\) time windows from first to last. We observe the blocks \(i+j\le K+1\) in the staircase and retain just \(i=1\) or \(j=1\) in the strips. Cohorts and windows may differ in size.

We remove the fixed effects with contrasts that respect this order. Start with an orthonormal basis of within-cohort contrasts for \(H\). For each successive cohort add its internal contrasts and one normalized comparison of its mean with the pooled mean of all preceding cohorts. Repeat the construction for dates, beginning with \(P\). We call the coordinates added at each step a *slice*. Let \(Z_{ij}\) be the interaction between row slice \(i\) and time slice \(j\).

This choice of coordinates preserves the information in the untreated cells. Every observed contrast uses only untreated outcomes because all earlier blocks to its left and above it are observed. The contrasts are orthogonal, and their number equals the number of observed cells less the dimension of the additive fit. They therefore span the residual space. For any completion that matches these contrasts, we can choose fixed effects to match the original observed means. Projecting the interaction into these coordinates preserves the upper bound on its rank.

Write \(a,b\) for the coordinates of the cohort comparison \(E-H\) and the time comparison \(F-P\). The two comparisons remove the fixed effects, giving
\[
                     \mu=B+a^\top Zb.
\]
Write their slice components as \(a_i e_i,b_j h_j\), where \(a_i,b_j\) are lengths and \(e_i,h_j\) are unit vectors. Omitting zero terms, we can separate the observed part of the correction from the part that requires extrapolation.
\[
 \begin{aligned}
 U&=B+\sum_{i+j\le K+1}a_i b_j e_i^\top Z_{ij}h_j,\\
 \mu&=U+\sum_{i+j>K+1}a_i b_j e_i^\top Z_{ij}h_j.
 \end{aligned}\tag{3}
\]
The first line generalizes (2). Both identities continue to hold for \(\Delta>0\) if \(Z\) includes the projected approximation error.

## When is the mean unique?

Equation (2) shows why the additive prediction changes when we observe \(LI\). To see whether these observations also narrow the set of possible values of \(\mu\), consider the three matrices available from the strips. Let \(X=Z_{\cdot 1}\) be the first block column, \(D=Z_{1\cdot}\) the first block row and \(A=Z_{11}\) their intersection. Define
\[
 f=a^\top X,\quad c=Db,\quad
 r_0=\operatorname{rank}(X)+\operatorname{rank}(D)-\operatorname{rank}(A).
\]
The vector \(f\) compares the early and never-treated cohorts during the initial period. The vector \(c\) compares the final and initial periods among never-treated units. The integer \(r_0\) is the minimum rank required by the strips.

\Needspace{9\baselineskip}

**Theorem 1 (Identification).** Suppose the fixed effects and factor loadings are unrestricted and the full staircase admits a completion with \(\Delta=0\) and interaction rank at most \(r\). The staircase and the strips yield the same identified set for \(\mu\). This set is the singleton \(\{B+fA^\dagger c\}\) if and only if
\[
 r=r_0,\qquad f\in\operatorname{row}(A),\qquad c\in\operatorname{col}(A).
\]
In every other case it is the real line. Here \(A^\dagger\) is the Moore–Penrose inverse.

*Proof.* Every completion has rank at least \(r_0\), by the rank inequality for two intersecting strips. If a full-data completion has rank below the cap, add a rank-one term at the terminal row and column contrasts. This changes the target by any prescribed amount and leaves each observed block intact.

It remains to examine a full-data completion of rank \(r\). Factor it as \(Z=\mathcal L\mathcal R^\top\) with both factors of full column rank. Let \(\mathcal L_H,\mathcal R_P\) denote their first slices. Put \(x=\mathcal L^\top a\) and \(y=\mathcal R^\top b\), so that the target correction equals \(x^\top y\). The terminal cohort meets only the initial time slice. We may therefore change its loading so as to add any \(u\in\ker\mathcal R_P\) to \(x\). Likewise we may add any \(v\in\ker\mathcal L_H\) to \(y\) by changing the final time loading. Both changes preserve the observed interactions. Refitting the fixed effects recovers the observed means. The resulting change in the target is
\[
                        u^\top y+x^\top v+u^\top v.
\]

The mixed term vanishes for all such shifts precisely when \(\ker\mathcal R_P\subseteq\operatorname{row}(\mathcal L_H)\). The intersection of these spaces has dimension \(\operatorname{rank}(\mathcal L_H)-\operatorname{rank}(A)\). The kernel has dimension \(r-\operatorname{rank}(\mathcal R_P)\). Since the factors have full column rank, \(\operatorname{rank}(D)=\operatorname{rank}(\mathcal L_H)\) and \(\operatorname{rank}(X)=\operatorname{rank}(\mathcal R_P)\). Equating the dimensions gives \(r=r_0\).

Under this inclusion, the two linear terms vanish for every shift exactly when \(x\in\operatorname{row}(\mathcal L_H)\) and \(y\in\operatorname{row}(\mathcal R_P)\). Equivalently, \(f\in\operatorname{row}(A)\) and \(c\in\operatorname{col}(A)\). Writing \(x=\mathcal L_H^\top p\) and \(y=\mathcal R_P^\top q\) then gives \(f=p^\top A\), \(c=Aq\) and \(x^\top y=p^\top A q=fA^\dagger c\). The strips thus fix the value for every completion. If any condition fails, we can hold one shift fixed and vary the other to obtain every real value, even with the interior blocks observed. \(\square\)

**Example.** A single entry can be determined even when its neighbors remain arbitrary. Suppose the first two rows and first two columns of the following matrix are observed.
\[
 \begin{pmatrix}
 1&0&0&0\\0&0&1&0\\0&1&u&v\\0&0&w&z
 \end{pmatrix}.
\]
The leading three-by-three minor has determinant \(-1\) for every \(u\), and the determinant of the whole matrix is \(-z\). A rank bound of three forces \(z=0\) while leaving \(u,v,w\) free. Raising the bound to four allows any \(z\). In both cases the common corner has rank one.

The compatibility assumption in Theorem 1 matters. The intermediate observations can rule out a proposed rank bound that fits both strips. The theorem compares the two sets of feasible means only after the bound has passed this check.

# How the intermediate observations improve precision

The overlap that aligns the two factor estimates in Bai and Ng (2021) enters Theorem 1 through the generalized inverse \(A^\dagger\). If the overlap \(A\) has a small positive singular value, a small error in that direction can produce a large change in \(fA^\dagger c\). In the scalar case, for example, \(f=c=0.1\) and \(A=0.01\) give a correction of 1. Changing \(A\) by just \(0.005\) in either direction gives corrections of \(2/3\) and \(2\). In all three cases the correction is uniquely determined.

To measure this sensitivity, let \(\mathcal P_\Omega\) keep the entries in the observed set \(\Omega\) and set the others to zero. For a class \(\mathcal M\) of panels define
\[
 \omega_\Omega(d)=\sup\{|\mu(M)-\mu(M')|:\ M,M'\in\mathcal M,\
       \|\mathcal P_\Omega(M-M')\|_F\le d\}.
\]
At \(d=0\) the two panels must agree on every observed mean. At \(d>0\) we allow small discrepancies. Requiring agreement over the intermediate block as well can sharply reduce the range of target differences at positive \(d\). We study the consequences for estimation in a model where the strength of the overlap can vary with panel size.

## A factor model with weak overlap

Let the number of cohorts \(K\) and the known rank \(r\ge2\) be fixed. Each cohort size and window length grows in proportion to \(n\). We observe \(Y=M+\varepsilon\) on \(\Omega\), with independent \(N(0,\sigma^2)\) errors and known \(\sigma\) bounded above and away from zero. The orthonormal contrasts in Section 2 preserve independence and variance.

Write \(Z_{ij}=R_i\Lambda S_j^\top\) for the low-rank part of the interaction. Normalize \(R_2,S_2\) to have orthonormal columns and let the positive diagonal entries of \(\Lambda\) be of order \(n\). In the three-cohort example, observing \(LI\) gives us the contrasts \(Z_{22}\), in which all \(r\) factors are strong.

We use \(s\) to measure how strongly the first cohort and the initial window reveal these same factors. Set
\[
 R_1=D_w\Lambda^{-1},\qquad S_1=E_w\Lambda^{-1},
\]
where all \(r\) singular values of \(D_w\) and \(E_w\) are of order \(s\). The two blocks \(Z_{12}\) and \(Z_{21}\) then have singular values of order \(s\), but their common corner is much weaker when \(s\ll n\).
\[
                         A=D_w\Lambda^{-1}E_w^\top.
\]
Its nonzero singular values have order \(s^2/n\). We assume bounded remaining loadings and allow interior choices of these loadings that can rotate in a two-dimensional factor plane. The rotations will let us compare panels that are difficult to distinguish from the strips.

## Precision under the two observation schemes

For each observation scheme we measure precision by the smallest worst-case root mean squared error (RMSE) among all estimators based on that scheme,
\[
 \mathfrak R_\Omega=\inf_{\widehat\mu}\sup_{M\in\mathcal M}
 \bigl\{\mathbb E_M[(\widehat\mu-\mu(M))^2]\bigr\}^{1/2}.
\]
An estimator with access to the staircase can always discard the intermediate observations. Thus \(\mathfrak R_{\rm full}\le \mathfrak R_{\rm strips}\). The size of the difference depends on \(s\).

\Needspace{10\baselineskip}

**Theorem 2 (Estimation rates).** Under the preceding factor and noise assumptions, take \(1\le s\le\bar c n\) and \(0\le\Delta\le\bar c n\) with the model bounds fixed. Up to constant factors, the two minimax errors satisfy
\[
 \begin{aligned}
 \mathfrak R_{\rm full}&\asymp\min\!\left\{1,\frac{\sigma+\Delta}{s}+\frac{\sigma^2\sqrt n}{s^2}\right\},\\
 \mathfrak R_{\rm strips}&\asymp\min\!\left\{1,\frac{(\sigma+\Delta)n}{s^2}\right\}.
 \end{aligned}
\]

For exact rank and fixed noise, the staircase permits uniform consistency when \(s\) grows faster than \(n^{1/4}\). The strips require growth faster than \(n^{1/2}\). To see the difference, take \(s=n^{3/8}\). The corner signal \(s^2/n=n^{-1/4}\) vanishes, even as each of the two links grows stronger. The full-data error falls at rate \(n^{-1/4}\), while the strip error stays bounded away from zero.

![Uniform consistency for \(s=n^\beta\), exact rank and fixed noise. Only the full staircase permits uniform consistency for \(1/4<\beta\le1/2\). At each critical exponent the corresponding error remains bounded away from zero.](figures/regimes.pdf){width=96%}

## Why the rates differ

*Proof sketch.* We first describe how to attain the rates and then explain what limits the accuracy of any estimator.

**Estimating the factors from the staircase.** The singular values of \(Z_{22}\) are of order \(n\), while the noise in that block has operator norm of order \(\sigma\sqrt n\). Its leading singular vectors give a basis in which to estimate the loadings of every cohort and window that meets the second column or row of blocks. The two exceptions are the earliest cohort and the final window. Each connects to the center through one of the strips.

For each of these two connections, the projected observations give a regression with noise in both the predictors and the response. The clean matrix \(W_0=[X_0,\ X_0u]\) has right null vector proportional to \((-u,1)\). Total least squares estimates the loading \(u\) from the right singular vector of the noisy matrix \(W=W_0+N\) associated with its smallest singular value.

The two terms in the full-data rate come from different parts of the regression error. The linear noise term and the approximation error contribute \((\sigma+\Delta)/s\). For the quadratic term, \(W\) has order \(n\) rows and a fixed number of columns. In \(W^\top W\), the expectation of \(N^\top N\) is a multiple of the identity, so it leaves the eigenvectors unchanged. Its centered fluctuations are of order \(\sigma^2\sqrt n\). Dividing by the squared singular-value gap of order \(s^2\) gives the second term.

One can separate estimation of the central directions from their evaluation by adding and subtracting the same independent Gaussian noise matrix with variance \(\sigma^2\). The two resulting views have zero covariance and are jointly Gaussian. Restricting the fitted slopes to the allowed range bounds the loss when the estimated direction is unstable.

**Estimating from the strips.** Without the central block we must align the two sets of factor coordinates through \(A\). Projecting onto the estimated factor directions reduces the corner to a fixed-dimensional matrix with error of order \(\sigma+\Delta\). Inverting it multiplies this error by order \(n/s^2\). Bounding the correction on unstable realizations gives the stated strip rate.

**Limits on precision.** To see why an alternative estimate based on the strips faces the same difficulty, rotate two factor directions through an angle \(t\). Rotating the initial time loadings and the remaining row loadings together preserves the strips outside the corner. For suitable interior loadings the target changes by order \(|t|\), while the corner changes by only \(O(|t|s^2/n)\). The Kullback–Leibler divergence between two Gaussian experiments whose means are distance \(d\) apart is \(d^2/(2\sigma^2)\). Taking \(|t|\) of order \(\min\{1,\sigma n/s^2\}\) keeps the two experiments hard to distinguish. Approximation error can absorb a corner change of order \(\Delta\), adding ambiguity of order \(\min\{1,\Delta n/s^2\}\).

The full-data lower bound uses uncertainty about the weak factor direction. Spreading that direction over order \(n\) coordinates with random signs cancels the first-order shift in the mixture distribution. In the weak-signal regime, the divergence between mixtures under a local rotation \(t\) is at most of order \(t^2s^4/(n\sigma^4)\). Keeping this quantity bounded gives the term \(\sigma^2\sqrt n/s^2\). Fixing the nuisance direction gives the testing bound \(\sigma/s\), and perturbing one observed strip within the approximation allowance gives \(\Delta/s\).

For a concrete illustration, return to \(s=n^{3/8}\). Reversing a factor direction in this construction can move the two corners apart by \(2s^2/n\). An approximation error of just \(n^{-1/4}\) in each panel can erase this difference from the strips while the target means remain a constant distance apart. The same reversal changes the central block by order \(n\). Observing the later cohort between adoption dates makes this difference visible.

# Nuclear-norm completion with all observations

The rates in Section 3 describe the best precision attainable with each observation pattern. We now give both analysts the full staircase and ask how much the choice of procedure matters. In particular, can a suitable penalty bring the nuclear-norm estimate arbitrarily close to the true mean whenever the factor model permits consistent estimation?

## The fitted mean

We use the specification of Athey et al. (2021) with unit and time effects and no covariates. For the full set of untreated outcomes \(\Omega\), the estimator solves
\[
 \min_{\eta,\gamma,L}\quad
 \frac12\left\|\mathcal P_{\Omega}
          (Y-\eta\mathbf 1^\top-\mathbf 1\gamma^\top-L)\right\|_F^2
       +\lambda\|L\|_* . \tag{4}
\]
The nuclear norm \(\|L\|_*\) sums the singular values of the interaction. The fixed effects carry no penalty. We use half the sum of squared residuals so that removing a block in Section 5 leaves the cost of a unit of nuclear norm unchanged at a fixed \(\lambda\).

Every positive penalty centers the fitted interaction across both units and dates. For example, let \(\Pi\) be the orthogonal projection that subtracts column means. The fixed effects absorb \(L-\Pi L\), leaving the residuals unchanged. Since \(L^\top L-L^\top\Pi L=L^\top(\mathrm{Id}-\Pi)L\) is positive semidefinite, centering can only reduce the singular values. If it removes a nonzero component, at least one singular value falls strictly. The same argument applies to row means.

We can therefore minimize over the fixed effects first and work with the observed contrasts from Section 2. This change of basis preserves the singular values of the centered interaction. Moreover, the weights of \(U\) in (3) lie in the space of the observed additive fit. The normal equations for the fixed effects imply that every fitted matrix gives the same reference value \(U(Y)\). All variation in the estimated target along the penalty path comes from the missing interactions in (3).

## A bound for every positive penalty

The observed contrasts limit how large each missing interaction can be. Extend the unit vectors \(e_i,h_j\) by zeros outside their slices. Let \(Y^c\) denote the data in contrast coordinates and let \(\mathcal P_\Omega\) now retain the corresponding observed blocks. Define
\[
 \rho_i=\|e_i^\top\mathcal P_\Omega Y^c\|_2,\qquad
 \tau_j=\|(\mathcal P_\Omega Y^c)h_j\|_2.
\]
These are the lengths of the observed row and column in the directions used to form the target. For every solution of (4),
\[
 |\widehat\mu_\lambda-U(Y)|\le
 C(Y):=\sum_{i+j>K+1}a_i b_j\sqrt{\rho_i\tau_j}
 \qquad(\lambda>0). \tag{5}
\]
One can calculate the interval in (5) before fitting the model. The same interval applies if the analyst selects the penalty by validation or inspects the entire path. Some points inside the interval may be unattainable. At exactly zero penalty the loss leaves the missing outcomes unspecified.

![The interval in (5) contains every positive-penalty prediction. In the example shown, the distance from \(U+C\) to the true mean is a lower bound on the error attainable by tuning.](figures/envelope.pdf){width=96%}

*Derivation.* Let \(\widehat Z\) be any fitted interaction in contrast coordinates. The optimality condition for \(\lambda>0\) gives a subgradient \(G\) supported on the observed blocks with
\[
 \mathcal P_\Omega(Y^c-\widehat Z)=\lambda G,\qquad
 G\in\partial\|\widehat Z\|_*,\qquad \|G\|_{\rm op}\le1.
\]
On the active singular spaces, \(G\) maps each right singular vector to its left counterpart. Its remaining component vanishes when multiplied by the corresponding singular vectors. Thus
\[
 G\widehat Z^\top=(\widehat Z\widehat Z^\top)^{1/2},\qquad
 G^\top\widehat Z=(\widehat Z^\top\widehat Z)^{1/2}.
\]

Expand the squared length of the observed row in \(Y^c\). Its cross term is \(2\lambda e_i^\top(\widehat Z\widehat Z^\top)^{1/2}e_i\ge0\), since \(G\) vanishes on the missing blocks. The observed fitted row therefore has length at most \(\rho_i\). Its inner product with the same row of \(G\), which has length at most one, bounds \(e_i^\top(\widehat Z\widehat Z^\top)^{1/2}e_i\) by \(\rho_i\). The column calculation gives the analogous bound \(\tau_j\). Cauchy–Schwarz in singular-vector coordinates yields
\[
 |e_i^\top\widehat Z h_j|
 \le \sqrt{e_i^\top(\widehat Z\widehat Z^\top)^{1/2}e_i}
       \sqrt{h_j^\top(\widehat Z^\top\widehat Z)^{1/2}h_j}
 \le \sqrt{\rho_i\tau_j}.
\]
Summing with the weights in (3) proves (5). \(\square\)

## When tuning cannot close the gap

A factor can explain substantial variation within a cohort even if its positive and negative loadings nearly cancel in the cohort mean. Its singular value may then be large while the row and column lengths in (5) remain small. This distinction lets us construct panels in which the true mean lies outside the interval for every positive penalty.

Consider the class in Section 3 with two additional restrictions. First, the projections of all nonterminal loadings onto their respective mean directions have norm at most a small fixed \(\epsilon\). Second, in the absence of noise and approximation error the target differs from the reference \(U\) by at least \(g>0\) in absolute value.

The weights \(a_i,b_j\) are of order \(n^{-1/2}\) or smaller. Each nonterminal mean direction contributes at most order \(\epsilon n\) in signal, and each terminal direction appears only through a weak link of order \(s\). The noise in a row or column contributes \(O_p(\sigma\sqrt n)\), and the approximation error contributes at most \(\Delta\). Summing over a fixed number of blocks gives
\[
 C(Y)=O(\epsilon)+O_p\!\left((s+\Delta+\sigma\sqrt n)/n\right).
\]
The reference \(U(Y)\) differs from its clean value by \(O_p((\sigma+\Delta)/n)\). For \(s,\Delta=o(n)\), fixed noise and sufficiently small \(\epsilon\) relative to \(g\), the interval therefore misses the target by a fixed margin with probability tending to one. At \(s=n^{3/8}\) and \(\Delta=0\), Theorem 2 still gives a consistent procedure using these same observations.

**Why the projection restriction matters.** A four-slice example illustrates how nuclear-norm completion can succeed even with weak overlap. Keep the strong center and the weak first link. Give the third row and time slices loading \(\kappa\), with \(0<\kappa<1\), along a central direction, and set the terminal loadings to zero. The interaction at the third pair of mean directions is missing. On the plane spanned by the central direction and the third mean direction, consider the matrix
\[
 \begin{pmatrix}1-\kappa^2&\kappa\\ \kappa&0\end{pmatrix}.
\]
Its lower-right zero respects the observation pattern. The eigenvalues are \(1\) and \(-\kappa^2\), and the eigenvector for \(1\) is proportional to \((1,\kappa)\). Extend this matrix by the identity on the other active observed directions and by zero on the remaining directions. The resulting matrix serves as a dual certificate for the nuclear norm.

To sketch the argument, the first two observed slices determine the leading subspace with a bounded inverse on their leading square. For \(\sqrt n\ll\lambda\ll n\), comparing the objective with the true interaction gives \(o_p(n)\) slack in the nuclear-norm bound from the certificate and \(o_p(n)\) observed Frobenius error. The gap \(1-\kappa^2\) controls the component outside the leading subspace. The observed square controls the component within it. The resulting \(o_p(n)\) interaction error contributes \(o_p(1)\) to the target mean.

**Using an auxiliary estimate.** Suppose a confidence interval for \(\mu\) lies entirely above \(U(Y)+C(Y)\). Whenever the interval covers \(\mu\), its lower endpoint lies closer to \(\mu\) than every positive-penalty estimate. The upper endpoint gives the corresponding improvement for an interval entirely below \(U(Y)-C(Y)\). When the intervals overlap, this comparison leaves the ranking open. Applying the argument requires a credible assessment of uncertainty in the auxiliary estimate.

# Residential electricity use in the United States

Consider predicting residential electricity use in 16 states in 2016–17. We have records for all 48 contiguous states in 2012–13 and a complete six-year history for 16 comparison states. For the remaining 16 states, we can also observe electricity use in 2014–15. We ask how much these two additional years improve the prediction for the first group. By assigning adoption dates artificially, we can check both predictions against the same observed outcomes.

## A paired prediction exercise

We use monthly residential sales and customer counts from the [U.S. Energy Information Administration's Form EIA-861M](https://www.eia.gov/electricity/data/eia861m/#sales) for January 2010 through December 2025. For each state and month we divide residential megawatt-hours sold by the number of residential customers and take the natural logarithm. Our target averages these logs over 16 early states and 24 final months. Each of the 384 state-months receives equal weight.

We divide the states into three groups of 16 using each of 24 fixed permutations. Each group takes one role in Figure 1. Moving the six-year panel forward in two-year steps gives five final windows from 2016–17 through 2024–25, with the same state assignments in every window. We reserve the earlier final window of 2014–15 for calibration.

For each assignment and window, we fit (4) with all six blocks and again after removing \(LI\). We compute the predictions by iteratively shrinking singular values, following the approach of Mazumder et al. (2010). We select the penalty by minimizing squared error in the held-out cohort mean during calibration. The candidate penalties are fractions \(\{0.01,0.03,0.07,0.15,0.30,0.60,1\}\) of the largest singular value of the masked contrast matrix. The six-block fit selects 0.15.

The main comparison holds the numerical penalty fixed within each pair. This isolates the effect of removing observations from the loss, although the five-block fit still inherits a penalty scale computed from all six blocks. We therefore report two further comparisons in which the five-block fit computes its own scale. One keeps the fraction at 0.15. The other selects the fraction separately in the calibration window and uses 0.01.

We saved the six-block forecasts before scoring the five evaluation windows. We subsequently returned to those windows to study the effect of removing \(LI\). The paired exercise thus reuses the original evaluation sample.

## Average gains and variation across periods

At the same penalty, including the intermediate outcomes lowers pooled RMSE by 2.54%, from 0.007775 to 0.007578 log units. Yet the six-block fit has smaller absolute error in only 56 of the 120 comparisons. Squared error gives greater weight to the size of each miss, so a few large improvements can outweigh more frequent small losses.

\begin{table}[H]
\centering
\caption{RMSE of the held-out mean of log residential sales per customer. Each period has 24 state assignments. The pooled row averages squared errors over all 120 targets before taking the square root.}
\small
\setlength{\tabcolsep}{5pt}
\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrr@{}}
\toprule
 & Six blocks & \multicolumn{3}{c}{Five blocks} \\
\cmidrule(lr){3-5}
Final period & Calibrated & Same \(\lambda\) & Retuned & Same fraction \\
\midrule
2016--17 & 0.007664 & 0.007480 & 0.008275 & 0.007492 \\
2018--19 & 0.005929 & 0.006136 & 0.005887 & 0.006159 \\
2020--21 & 0.006620 & 0.006228 & 0.006142 & 0.006221 \\
2022--23 & 0.008970 & 0.009761 & 0.008948 & 0.009653 \\
2024--25 & 0.008302 & 0.008636 & 0.009112 & 0.008662 \\
\midrule
Pooled & 0.007578 & 0.007775 & 0.007797 & 0.007759 \\
\bottomrule
\end{tabular*}
\end{table}

As Figure 4 shows, the largest gain at a common penalty comes in 2022–23. Adding the intermediate block reduces RMSE from 0.009761 to 0.008970. When the five-block fit selects its own penalty, its error falls to 0.008948, effectively eliminating the advantage. In 2020–21, including the intermediate block raises error under all three comparisons. Across periods, the six-block advantage is 2.81% with separate calibration and 2.33% at a common fraction.

![Panel A compares the same target at the same numerical penalty in each period. Panel B compares pooled prediction errors across estimators. Lower values indicate smaller errors.](figures/eia.pdf){width=100%}

A rank-two implementation of the total least squares (TLS) approach in Section 3 fares worse in this panel. Its pooled RMSE is 0.010341, compared with 0.008039 for the additive prediction and 0.007578 for six-block nuclear-norm completion.

We also checked whether the TLS estimate would trigger a correction. The code constructs an interval around TLS and compares it with a range centered on \(U(Y)\). For this check the code uses a separate three-cohort bound based on the spectral norms of the strips, distinct from the general bound in (5). If the intervals are disjoint, the rule moves the nuclear-norm prediction halfway toward the nearer endpoint of the TLS interval. We set the TLS radius to the empirical 90th percentile of absolute rank-two errors in 2014–15, about 0.01372. This calibration provides a descriptive check with uncertain coverage. The rule left all 120 predictions unchanged.

Two features of the exercise limit inference. First, the state assignments share calendar shocks and the six-year panels overlap. Treating the 120 errors as independent replications would overstate the amount of independent information. Second, the outcomes we uncover include realized weather and calendar shocks. Theorem 2 concerns a structural mean in a fixed-rank model with independent Gaussian errors. The exercise measures prediction error under staggered missingness and leaves the latent rank, error dependence and effects of any actual policy open.

\clearpage

# Conclusion

Return to the school districts that adopt in January. Their fall outcomes tell us how common changes affected those districts while they were still untreated. In the exact model, once the rank bound is compatible with the full panel, the range of possible spring means for the September districts is already determined by the outer strips. In a noisy panel, the fall observations can reveal a factor direction that the strips measure too weakly for consistent estimation.

How much of this information reaches a prediction depends on the estimator. The nuclear-norm bound identifies a class of panels in which every positive penalty misses the target. In the electricity exercise, nuclear-norm completion gives the lowest pooled error among the methods compared. Retaining the later states' observations improves its pooled performance modestly, with gains concentrated in particular periods.

For an applied study, a useful next step is to ask whether the strength of the overlap predicts when later observations will help. One could measure the relevant singular values in successive pre-policy windows and compare them with subsequent errors on withheld cohort means. Repeating that exercise across independent panels would help assess how well the precision calculation carries over to outcomes with common shocks and serial dependence.

\small

# Data and replication {.unnumbered}

The [project repository](https://github.com/minikouda/stat_256_final_project) contains the manuscript, figures, estimation code and saved predictions. From the repository root, run \texttt{python3 replication/verify\_table.py} to reproduce Table 1 from the saved forecasts. The script matches predictions by final window and state assignment. The README gives instructions for rebuilding the figures and fitting the models from the [EIA workbook](https://www.eia.gov/electricity/data/state/xls/861m/HS861M%202010-.xlsx). It also records the workbook checksum because EIA revises historical observations.

\newpage

# References {.unnumbered}

\setlength{\parskip}{0.55em}
\setlength{\parindent}{0pt}
\newcommand{\bibentryline}{\hangindent=1.5em\hangafter=1\noindent}

\bibentryline Abadie, A., Diamond, A., and Hainmueller, J. (2010). [Synthetic control methods for comparative case studies: Estimating the effect of California's tobacco control program](https://doi.org/10.1198/jasa.2009.ap08746). *Journal of the American Statistical Association*, 105(490), 493–505.

\bibentryline Athey, S., Bayati, M., Doudchenko, N., Imbens, G. W., and Khosravi, K. (2021). [Matrix completion methods for causal panel data models](https://doi.org/10.1080/01621459.2021.1891924). *Journal of the American Statistical Association*, 116(536), 1716–1730.

\bibentryline Bai, J. (2009). [Panel data models with interactive fixed effects](https://doi.org/10.3982/ECTA6135). *Econometrica*, 77(4), 1229–1279.

\bibentryline Bai, J., and Ng, S. (2021). [Matrix completion, counterfactuals, and factor analysis of missing data](https://doi.org/10.1080/01621459.2021.1967163). *Journal of the American Statistical Association*, 116(536), 1746–1763.

\bibentryline Bordino, A., Berrett, T. B., and Klopp, O. (2026). [Estimation of linear functionals in multilayer panels under staggered adoption](https://arxiv.org/abs/2607.06330). arXiv:2607.06330.

\bibentryline Cai, T., Cai, T. T., and Zhang, A. (2016). [Structured matrix completion with applications to genomic data integration](https://doi.org/10.1080/01621459.2015.1021005). *Journal of the American Statistical Association*, 111(514), 621–633.

\bibentryline Candès, E. J., and Recht, B. (2009). [Exact matrix completion via convex optimization](https://doi.org/10.1007/s10208-009-9045-5). *Foundations of Computational Mathematics*, 9, 717–772.

\bibentryline Mazumder, R., Hastie, T., and Tibshirani, R. (2010). [Spectral regularization algorithms for learning large incomplete matrices](https://jmlr.org/papers/v11/mazumder10a.html). *Journal of Machine Learning Research*, 11, 2287–2322.

\bibentryline U.S. Energy Information Administration. [Form EIA-861M, detailed monthly sales and customer data](https://www.eia.gov/electricity/data/eia861m/). Historical sales and revenue workbook, 2010 onward.

\bibentryline Wang, F. (2022). [Uniqueness of low rank matrix completion and Schur complement](https://arxiv.org/abs/2206.15018). arXiv:2206.15018.

\bibentryline Yan, Y., and Wainwright, M. J. (2024). [Entrywise inference for missing panel data: A simple and instance-optimal approach](https://arxiv.org/abs/2401.13665). arXiv:2401.13665.
