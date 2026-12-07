# Facet interpolation for weighted regression selection

**Abstract.** We study the risk incurred by training a weighted least-squares learner on at most $d+1$ observations from a finite dataset with $d$ parameters. For $N=d+3$, the conjectured upper bound holds for every response of positive optimal full loss if the design retains full rank after deleting any two rows. The proof represents the residual space by a Gale diagram and constructs weighted fits through its supporting facets. Determinant-weighted interpolation gives a bound on the risk contribution of each facet. We also obtain sufficient conditions on the Gale polytope for arbitrary original sample size.

## Model and result

Let $X\in\mathbb R^{N\times d}$ have column rank $d\ge2$ and let $y\in\mathbb R^N$. Write $V=\operatorname{col}X$ and $W=V^\perp$. The full fitted response $y^*=\operatorname{proj}_V y$ has residual $e=y-y^*$. Assume that the full-data optimal loss $L^*=\|e\|_2^2$ is positive. The selector gives nonnegative training weights to at most $d+1$ original rows. The learner returns the weighted least-squares minimizer of least Euclidean norm. Evaluation uses all original observations with unit weights.

The $d+1$ case of Zhang's conjecture predicts the following value for the supremum, over finite datasets, of the infimal attainable loss ratio:

$$
1+B_d,\qquad B_d=\frac{\lfloor d^2/4\rfloor}{d}.
$$

The companion paper proves this identity when the supremum is restricted to $N\le d+2$. The main result here extends the upper bound to $N=d+3$ under a rank condition. Several more general sufficient conditions follow from the same argument. The unrestricted upper bound remains open. [Companion proof](proof.md) · [Original conjecture](https://arxiv.org/abs/2608.28007)

## A bound from one facet

Write $r=N-d\ge2$ and $q=r-1$. Assume initially that $e_i\ne0$ whenever the coordinate functional $w\mapsto w_i$ on $W$ is nonzero. Keep the rows with identically zero coordinate functional, with weight one, throughout. Choose a basis of $W$ starting with $e$. At each remaining row the column of coordinate evaluations has the form $e_i(1,p_i)$, with $p_i\in\mathbb R^{r-1}$. These points affinely span their ambient space by the rank of the basis matrix. Let $P=\operatorname{conv}\{p_i\}$. Replacing the other basis vectors applies an invertible affine map to the points.

**Lemma.** Let $H$ be the full set of row indices whose $p_i$ lie on a facet of $P$, including multiplicities and points in the relative interior of the facet. Set $m=|H|$, $E_H=\sum_{i\in H} e_i^2$ and $K_H=m-q$. Some training selection of $d+1$ rows has full column rank and loss at most $L^*+K_HE_H$.

**Proof.** Give the rows outside $H$ the weights from an affine supporting function that is positive off the facet and zero on it. At identically zero coordinate functionals use weight one as stipulated above. The coordinatewise product of weights and $e$ is a vector of $W$, so $y^*$ satisfies the weighted normal equations of the off-facet objective.

Let $G$ have $q$ independent rows spanning the restrictions of $W$ to $H$. This rank follows because the augmented vectors $(1,p_i)$ on a facet span a $q$-dimensional linear subspace and $e_i\ne0$ there. Let $e_H$ be the restricted residual and $b=Ge_H$. For any set $D\subseteq H$ of $q$ column indices for which $G_D$ is invertible, define $z$ on $H$ by $z_D=G_D^{-1}b$ and $z_{H\setminus D}=0$. The displacement $h=e_H-z$, extended by zero off $H$, belongs to $V$ because $Gh=0$. The fitted vector $y^*+h$ minimizes the off-facet objective and interpolates every row in $H\setminus D$. Include those rows with unit weight and omit $D$. Any fitted perturbation vanishing on the selected rows would be supported on $D$ and annihilated by $G_D$, so the selected design has full column rank. The fit uses $N-q=d+1$ rows. Since $e_H$ is in the row space of $G$ and $h$ is orthogonal to it, the full loss increases by $\|h\|_2^2=\|z\|_2^2-E_H$.

Sample $D$ with probability proportional to $\det(G_D)^2$. The normalizer is $\det(GG^\top)$ by Cauchy–Binet. By Cramer's rule, $\det(G_D)^2\|z\|_2^2$ is the sum of squared determinants obtained by replacing each column of $G_D$ in turn by $b$. Extending that sum over all $q$-element subsets, including singular ones, can only increase it. A subset $T$ of $q-1$ columns then occurs $m-q+1$ times, with the appended column $b$. Cauchy–Binet applied to $[G,b]$, followed by the matrix determinant lemma, gives

$$
\begin{aligned}
\mathbb E\|z\|_2^2
&\le\frac{m-q+1}{\det(GG^\top)}\sum_{|T|=q-1}\det([G_T,b])^2\\
&=(m-q+1)b^\top(GG^\top)^{-1}b=(m-q+1)E_H.
\end{aligned}
$$

The last equality uses $e_H\in\operatorname{row}G$. A basis attaining at most the average proves the lemma. The same rank computation shows that the subspace of fitted displacements supported on $H$ has dimension $K_H$.

## Geometric sufficient conditions

**Two disjoint facets.** If $P$ has two disjoint facets, their row sets are disjoint. Their fitted displacement subspaces lie in direct sum inside $V$, so $K_1+K_2\le d$. If either dimension is zero the lemma attains the full optimum. Otherwise their energies satisfy

$$
\min(K_1E_1,K_2E_2)\le
\frac{K_1K_2}{K_1+K_2}(E_1+E_2)\le B_d\|e\|_2^2.
$$

The last inequality follows because $uv/(u+v)$ increases in each positive variable and the product at fixed integer sum is largest for a balanced pair. In residual dimension three, a polygon with at least four vertices always has two disjoint edges. The proof allows repetitions, interior points and collinear points on its edges.

**Simplex with boundary points at vertices.** Suppose $P$ is a simplex and every $p_i$ on its boundary is a vertex. At each vertex $j$, let $A_j$ be its index set, $a_j=|A_j|-1$ and $E_j=\sum_{i\in A_j}e_i^2$. On the facet opposite vertex $\ell$, the corresponding augmented vectors $(1,p_j)$ are independent. Thus the equations for $z$ separate by vertex, requiring $\sum_{i\in A_j}e_i z_i=E_j$ in each group $j\ne\ell$. Choose the pivot in each group with the largest $|e_i|$. The resulting squared norm is $E_j^2/e_i^2$ and its excess is at most $a_jE_j$. The fitted displacement subspaces supported on the individual groups have dimensions $a_j$, with disjoint supports, so $\sum_j a_j\le d$.

Set $c_j=a_jE_j$ and exclude a vertex maximizing $c_j$. The total excess is at most $\sum_j c_j-\max_j c_j$. For $t\ge0$, let $S_t=\{j:c_j>t\}$. This excess bound equals $\int_0^\infty\max(|S_t|-1,0)\,dt$. For $h=|S_t|\ge2$,

$$
\frac{h-1}{\sum_{j\in S_t}1/a_j}\le B_d.
$$

For $h=2$ this is the preceding harmonic bound. For $h\ge3$, Cauchy–Schwarz bounds the left side by $d(h-1)/h^2\le2d/9\le B_d$, since $d\ge3$ in this case. Integrating gives excess at most $B_d\sum_{j:a_j>0}E_j\le B_d\|e\|_2^2$.

**Triangle with three simple corners.** Suppose $r=3$ and each vertex of the triangular $P$ occurs only once. Let $H_1,H_2,H_3$ be the edge index sets and set $K_i=|H_i|-2$. If $K_i=0$ for any edge the lemma attains $L^*$. Otherwise every index belongs to at most two edges and the $K_i$ count only the observations strictly within edges. Hence $\sum_i K_i\le N-3=d$ and

$$
\frac{\min_i K_iE_{H_i}}{\|e\|_2^2}
\le \frac{2}{\sum_i 1/K_i}\le\frac{2d}{9}\le B_d.
$$

The first inequality follows by lower-bounding each $E_{H_i}$ by the minimum excess bound divided by $K_i$ and using $\sum_i E_{H_i}\le2\|e\|_2^2$. Three positive $K_i$ require $d\ge3$, as used in the last step. Together these sufficient conditions leave the mixed cases of triangular configurations with repeated corners and points strictly inside an edge.

## The upper bound when $N=d+3$

**Corollary.** Suppose deleting any two rows of $X\in\mathbb R^{(d+3)\times d}$ preserves column rank. For every response with positive optimal full loss, the infimal attainable ratio using at most $d+1$ training rows is at most $1+B_d$.

If deleting the indices $D$ reduces rank, there is a nonzero vector of $V$ supported on $D$, and conversely. Equivalently, the columns at $D$ of a basis matrix of $W$ are dependent. Thus the hypothesis says that all pairs of columns of that matrix are independent. If the residual has no zero coordinates, the normalized points $p_i$ are pairwise distinct. Their planar hull is either a polygon with at least four vertices or a triangle with three simple corners. Both cases satisfy the bound already proved.

For an exceptional residual $e$ having zero coordinates, approximate it within $W$ by $e_j$ with none. The forbidden coordinate hyperplanes are all proper because each pair of columns is independent. Hold the full prediction fixed, so the responses $y_j=y^*+e_j$ converge to $y$. The selected weights can vary with $j$. For a fixed $X$, all full-rank weighted least-squares solution maps nevertheless have a common finite operator-norm bound. For diagonal weights $t\ge0$ with $X^\top\operatorname{diag}(t)X$ invertible, Cramer's rule and Cauchy–Binet give

$$
\widehat\beta_t(y)=
\sum_{\substack{|B|=d\\\det X_B\ne0}}
\frac{\det(X_B)^2\prod_{i\in B}t_i}
     {\det(X^\top\operatorname{diag}(t)X)}
X_B^{-1}y_B.
$$

To see the numerator identity in Cramer's rule, replace the relevant column of $X$ by $y$ in the right factor of $X^\top\operatorname{diag}(t)X$, then expand by Cauchy–Binet. The coefficients sum to one by Cauchy–Binet for the unchanged matrix. The finitely many fixed interpolation maps have bounded operator norm. Applying the selected weights for $y_j$ to $y$ therefore changes each fitted vector by an amount tending to zero. The full residual norms converge, and taking the infimum over these selections for $y$ proves the claim. This argument gives the bound on the infimum even if the weights used along the approximation do not attain it for the limiting response.

**A design with some dependent $d$-row subsets.** Take $N=9$ and $d=6$. Let the columns of a basis matrix of $W$ be the nine vectors $(1,s,t)$ with $s,t\in\{0,1,2\}$, and take the column space of $X$ to be its kernel. The columns are pairwise independent, but three collinear grid points give dependent columns. By the rank-equivalence argument, deleting any two rows preserves rank while some six-row subsets are dependent. For the residual $e=\boldsymbol 1$, the Gale polygon is a square. On one edge, take $z=3/2$ at each endpoint and zero at its midpoint. This preserves the sum and first moment on that edge. The excess is $9/2-3=3/2$ and $L^*=9$, so this particular selected fit has ratio $7/6$.

## Reproduction

Run [check-facets.js](../verification/check-facets.js) with Node.js. It checks the rank-two facet determinant identities and basis bound using integer arithmetic, including repeated facet coordinates. The [recorded output](../verification/facets-output.txt) lists 900 facet matrices and 12,900 nonsingular pivot pairs, with a strict determinant-weighted average bound in 740 of the matrices. The general-dimensional results use the analytical arguments above.

## References

- Steve Hanneke, Shay Moran, Alexander Shlimovich and Amir Yehudayoff. *Open Problem: Data Selection for Regression Tasks*. COLT 2025. [Published paper](https://proceedings.mlr.press/v291/hanneke25e.html)
- Guangjian Zhang. *Exact Risk Ratios for Weighted Data Selection in Linear Regression*. Conjecture 7.2 and Appendix C. [arXiv:2608.28007](https://arxiv.org/abs/2608.28007)
- Zhongxuan Liu and Hongzhi Wang. *Weighted Data Selection: Sharp Upper-Half and Five-Dimensional Laws*. [arXiv:2610.00101](https://arxiv.org/abs/2610.00101)
