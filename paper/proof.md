# One extra training point in weighted least squares

## The question

Let the finite data set have design matrix $X\in\mathbb R^{N\times d}$ and response $y\in\mathbb R^N$. Use the full loss $L(w)=\|y-Xw\|_2^2$ and assume $L^*=\min_w L(w)>0$. Dividing the loss by $N$ gives the same risk ratio. A selector chooses nonnegative training weights $w_i'$ on at most $d+1$ original indices. The learner returns the least Euclidean norm minimizer of the resulting weighted sum of squared errors. Let $F(d,d+1)$ be the supremum, over finite datasets, of the infimal attainable ratio $L(\widehat w)/L^*$.

For $d\ge2$ the one-extra-point case of Zhang's Conjecture 7.2 predicts

$$
F(d,d+1)=1+B_d,\qquad B_d=\frac{\lfloor d^2/4\rfloor}{d}.
$$

Hanneke, Moran, Shlimovich and Yehudayoff posed the underlying minimax question at COLT 2025. Zhang established the general simplex-block lower bound, several exact cells, and a theorem for block systems. His Appendix G.5 uses two extreme rays when a minimal positive spanning set has size $d+2$ and two circuit flats cover the nonzero features. Liu and Wang give additional unrestricted cases including $(d,n)=(5,6)$. Their upper-half law covers budgets at least $\lceil3d/2\rceil$. The proof below takes a different restriction: it bounds the size of the *original* dataset and allows its rows to interact arbitrarily. No priority claim is made. [COLT problem](https://proceedings.mlr.press/v291/hanneke25e.html) · [Zhang, Conjecture 7.2 and Appendix C](https://arxiv.org/pdf/2608.28007) · [Upper-half and five-dimensional results](https://arxiv.org/abs/2610.00101)

## Theorem

For every $d\ge2$, if the supremum is taken over datasets with $N\le d+2$, its value is exactly $1+B_d$. The full-column-rank upper bound uses two possible weightings followed by interpolation on a single group of rows. The statement also holds with strictly positive original evaluation weights after multiplying each row and its response by the square root of its original weight. Reweighting of the resulting rows and reweighting of the original rows give the same set of training objectives.

## Upper bound in residual dimension two

If $N\le d+1$, train on every observation with its original weight. Suppose $N=d+2$ and $\operatorname{rank}X=d$. Let $V=\operatorname{col}X$, $H$ its orthogonal projector, $y^*=Hy$, and $e=y-y^*$. The fitted-value vectors have the form $y^*+h$, $h\in V$, and their full risks are $\|e\|^2+\|h\|^2$. Pick $v$ orthogonal to $e$ such that $e,v$ span $V^\perp$.

First assume that whenever $e_i=0$, every vector in $V^\perp$ vanishes in coordinate $i$. Such coordinates can simply be kept during training. On the remaining coordinates put $c_i=v_i/e_i$. Since $\sum e_i^2 c_i=0$ and $v$ is nonzero, the maximum $c_+$ is positive and the minimum $c_-$ is negative. Let $A_+$ and $A_-$ be their disjoint sets of maximizers and minimizers.

Fix either of the two extreme groups $A$, and let $c$ be its common value. Assign weights $t_i=1-c_i/c$ where $e_i\ne0$, and assign weight one on the coordinates for which $e_i=0$. The weights vanish exactly on $A$, are strictly positive elsewhere, and satisfy

$$
(t_ie_i)_{i=1}^N=e-v/c\in V^\perp.
$$

Consequently $y^*$ minimizes the weighted least-squares loss off $A$. A vector $h$ supported on $A$ belongs to $V$ precisely when $\sum_{i\in A}e_i h_i=0$, since $v_i=c e_i$ there and $V^\perp$ has dimension two.

Write $E_A=\sum_{i\in A}e_i^2$, choose $j\in A$ of maximal $|e_j|$, and set

$$
 h_i=e_i\ (i\in A\setminus\{j\}),\qquad
 h_j=-\frac{E_A-e_j^2}{e_j},\qquad h_i=0\ (i\notin A).
$$

This $h$ belongs to $V$. Give the rows in $A\setminus\{j\}$ weight one and leave row $j$ unselected. The fitted values $y^*+h$ simultaneously minimize the outside objective and interpolate every added row. The retained rows have full column rank: a vector of $V$ supported only at $j$ is zero by orthogonality to $e$ and $e_j\ne0$. The learner therefore attains these fitted values. Direct substitution gives

$$
 \|h\|^2=E_A(E_A/e_j^2-1)\le (|A|-1)E_A. \tag{1}
$$

Let $r=|A_+|-1$, $s=|A_-|-1$. If either is zero one selection is exact. Otherwise the smaller of the two costs is at most
$\frac{rs}{r+s}(E_{A_+}+E_{A_-})$. This follows by bounding each energy from below in terms of the smaller cost. The groups are disjoint, so $r+s\le d$. Among positive integer pairs with $r+s\le d$, $rs/(r+s)$ is maximized at $r=\lfloor d/2\rfloor$, $s=\lceil d/2\rceil$: the function increases in either variable and at fixed sum the product is largest when the variables differ by at most one. Thus (1) proves the bound.

### Exceptional response vectors

If the generic-response condition fails, there is an index $j$ with $e_j=0$ and a vector $z\in V^\perp$ with $z_j\ne0$. Delete row $j$ and give all other rows their original weights. The full optimum still satisfies the normal equations because the deleted row contributed $e_j x_j=0$. The remaining rows retain full column rank: a fitted displacement supported only on $j$ must be orthogonal to $z$, hence zero. Thus the selected fit attains $L^*$ exactly. Together with the two extreme-group constructions this gives an actual selection for every full-rank dataset with $N=d+2$.

### Rank-deficient designs

For $N=d+2$ and $t=\operatorname{rank} X<d$, restrict to $t$ independent columns spanning the same prediction space. Write $p_i=1-H_{ii}$, so $\sum_i p_i=N-t$. If any $H_{ii}=0$, the corresponding design row is zero and deleting it leaves all fitted values unchanged. This already gives ratio one (and covers rank zero). In the remaining case every $1-p_i=H_{ii}$ is strictly positive. For $p_i>0$, deleting row $i$ and keeping the original weights gives full predicted-value excess $e_i^2(1-p_i)/p_i^2$. To verify this identity, let $b_i$ be the $i$-th coordinate vector. The displacement $-H b_i e_i/p_i$ belongs to $V$ and the corresponding off-$i$ residual is orthogonal to $V$ after its $i$-th coordinate is set to zero. Because $p_i>0$, the remaining rows span the whole fitted-value space, so the minimum-norm tie rule in the original coordinates has the same predictions. If $p_i=0$ then $e_i=0$. Taking the minimum over $p_i>0$ and using Cauchy--Schwarz yields

$$
 \frac{\min_{i:p_i>0}\|h^{(-i)}\|^2}{\|e\|^2}
 \le \left(\sum_i \frac{p_i^2}{1-p_i}\right)^{-1}
 \le \frac{t}{(N-t)^2}.
$$

The last quantity is at most $(d-1)/9\le B_d$. This completes the upper bound.

## A matching witness including rank-deficient training selections

This specialization of Zhang's simplex construction also explains the balanced dimensions. Take $r=\lfloor d/2\rfloor$, $s=\lceil d/2\rceil$. In two orthogonal coordinate blocks of dimensions $m=r,s$, use the $m+1$ rows $-\boldsymbol 1,e_1,\ldots,e_m$. The response for row $x$ in block $m$ is $x^T w^*_m+a_m$, where $a_m=1/\sqrt{m(m+1)}$ and $w^*_m=M(1,2,\ldots,m)^T$. The rows in each block sum to zero, so $w^*$ minimizes full loss and $L^*=1/r+1/s$; here and below the sum is over the two blocks even if $r=s$.

If exactly $m$ rows in a block are selected with positive weights, they form a basis and interpolate regardless of their weights. The missing row has residual $(m+1)a_m$. The block's loss rises by $m(m+1)a_m^2=1$. With $d+1$ rows at most, a full-rank selection must miss at least one row; keeping one block complete at original weights and all but one row of the other attains excess one.

It remains to check what happens if a selector sacrifices rank. Its minimum-norm estimate in a deficient block belongs to the span $U$ of the selected rows, for all positive training weights. The vector $u=(1,2,\ldots,m)^T$ lies in no such span. If $-\boldsymbol 1$ is absent, some coordinate in $U$ vanishes. If that row is present, at least two axis vectors are absent and those two coordinates agree on $U$. There are finitely many deficient supports. Choose $M$ so that $M\,\mathrm{dist}(u,U)>1$ for all of them in both blocks. Since the full Gram matrix in each block dominates the identity, a deficient selection then has excess strictly greater than one. The optimal attainable ratio is exactly $1+(1/r+1/s)^{-1}=1+B_d$.

## Equality forces a two-block geometry

Suppose a dataset with $N\le d+2$ has optimal ratio $1+B_d$. Since $B_d>0$ and $(d-1)/9<B_d$, the previous arguments force $N=d+2$, full column rank, and the generic-response condition used in the extreme-group argument. Each upper bound following (1) must then be an equality. In particular $r+s=d$ (strict monotonicity in either positive integer), the two group sizes are $\lfloor d/2\rfloor+1$ and $\lceil d/2\rceil+1$, and the groups exhaust all $d+2$ rows. Also $rE_{A_+}=sE_{A_-}$ and the absolute residuals are constant within each group. The last assertion holds in both groups because the two coarse costs $(|A|-1)E_A$ already agree, and a strict improvement on either side of (1) would lower the optimum.

The residual space itself must therefore be $\operatorname{span}\{e\mathbf 1_{A_+},e\mathbf 1_{A_-}\}$, where these products are taken coordinatewise. Indeed $v$ has different constant slopes relative to $e$ on the two groups, so this follows by taking two independent linear combinations. In fitted-value coordinates the design splits into the two hyperplanes perpendicular to the respective group residuals. This is a necessary characterization; for a particular unshifted response, a deficient selection may still improve the ratio. The large shift in the witness above ensures that it cannot.

## Exact selection for an arbitrary sample size in general position

There is also a sufficient design condition that does not limit $N$. Suppose $X$ has column rank $d$ and every subset of at most $d$ rows is linearly independent. For every $y$ with $L^*>0$, some weighted selection of at most $d+1$ rows achieves full loss $L^*$ exactly.

Indeed the vectors $g_i=e_i x_i$, for $e_i\ne0$, sum to zero by the full normal equations. Their convex hull contains zero. By Carathéodory's theorem some convex combination supported on at most $d+1$ of them equals zero. Discard zero coefficients. Any at most $d$ of these vectors are linearly independent by the design assumption, so the chosen support has exactly $d+1$ rows, spans the feature space and has strictly positive coefficients on it. Use those coefficients as the training weights. The full-data minimizer satisfies the weighted normal equations and is the unique weighted minimizer. This proves the claim, including the case of some zero residuals elsewhere. For an absolutely continuous joint distribution of the design entries the linear-independence condition holds with probability one for fixed finite $N\ge d$.

## A certificate for larger datasets

The same argument gives a useful, checkable sufficient condition beyond $N=d+2$. Suppose $X$ has full column rank, $\dim V^\perp\ge2$, and the residual $e$ satisfies the generic-response condition above. Discard from the slope calculation any coordinates at which every residual-space vector vanishes, and keep their outside weights equal to one. For each other row define the linear functional $f_i(z)=z_i/e_i$ on $V^\perp$. Choose $v\in V^\perp\cap e^\perp$ so that $f_i(v)\ne f_j(v)$ whenever $f_i\ne f_j$. This is possible off a finite union of proper hyperplanes: all the functionals equal one at $e$, so two that differ must differ on $e^\perp\cap V^\perp$. The chosen direction has slopes of both signs. Within either extreme group $A$, the coordinate restrictions of *all* residual-space vectors are multiples of $e_A$. Thus a fitted displacement supported on $A$ lies in $V$ exactly when it is orthogonal to $e_A$, regardless of the residual dimension.

Let $d_A$ be the rank of the rows outside $A$. The space of displacements supported inside $A$ has dimension $|A|-1$, so $d_A=d-|A|+1$. Suppose, for each of the two extreme groups, there exist at most $d_A+1$ outside rows with strictly positive weights that (i) span the outside row space and (ii) have weighted gradient sum zero at the full optimum. Then the ratio is at most $1+B_d$ with the original $d+1$ budget, for arbitrary $N$.

Indeed the indicated outside rows admit $y^*$ as an optimum. Replace all outside rows by this certificate and add the $|A|-1$ interpolated inside rows used in (1). The total is at most $d_A+1+|A|-1=d+1$. Any perturbation vanishing on these rows vanishes on all outside rows by (i) and is then supported only on $j$, hence it is zero by $e_j\ne0$. The loss bound (1) is unchanged. The spaces of fitted displacements supported on $A_+$ and $A_-$ have disjoint supports. Their dimensions add to at most $d$, which again gives $r+s\le d$ and proves the harmonic bound.

With larger datasets the slope tilt gives a positive weighted stationary objective on *all* outside rows. Carathéodory can preserve stationarity with at most $d_A+1$ rows, but the resulting rows may fail to span the outside row space. Proving the universal upper bound still requires a way to secure both properties at the same budget or another argument.
