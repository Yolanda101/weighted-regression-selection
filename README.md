# Weighted regression selection | 加权最小二乘选样

[基础证明 PDF](paper/proof.pdf) · [补充证明 PDF](paper/extension.pdf) · [复算材料](verification/)

**原始样本量 $N\le d+2$ 时已求出精确最坏风险比。在 $N=d+3$ 时，若删去任意两行后仍满列秩，猜想上界对每个最优全样本损失为正的响应向量成立。** 任意样本量和任意设计的一般猜想仍开放。

设 $X\in\mathbb R^{N\times d}$、$y\in\mathbb R^N$。选样者可以看见全部样本及其响应，最多保留 $d+1$ 行，并自行指定非负训练权重。学习器取加权最小二乘解中欧氏范数最小的解。用全部原始样本计算损失 $L(\beta)=\|X\beta-y\|_2^2$，假设最优全样本损失 $L^*>0$。记 $F(d,d+1)$ 为各有限数据集的最坏损失比，每个数据集允许选样者对可实现的损失比取下确界。Zhang 猜想的这一特例为

$$
F(d,d+1)=1+\frac{\lfloor d^2/4\rfloor}{d},\qquad d\ge2.
$$

## 本次证明

- 对任意维数和至多 $d+2$ 个原始样本，得到了上述等式。困难情形是从 $d+2$ 行中舍去一行。设 $e$ 是全样本残差，$v$ 是残差空间内另一个独立方向。坐标比值 $v_i/e_i$ 的最大值和最小值分别给出一种合法加权，两种方案择优便得到所需上界。文中单独处理了零残差坐标、秩不足和最小范数规则。
- 在 $N\le d+2$ 的数据中，达到最坏值必定要求 $N=d+2$、满列秩，且行分为两组。两组大小分别是 $\lfloor d/2\rfloor+1$ 和 $\lceil d/2\rceil+1$，组内绝对残差必须相等。平移后的双单纯形例子实现这个界。
- 对任意原始样本数，若任意至多 $d$ 行都线性无关，能选出 $d+1$ 行及正权重，精确达到全样本最优损失。证明使用全样本正规方程和 Carathéodory 定理。对行之间有特殊依赖且 $N>d+2$ 的数据，正文还给出一个可核对的充分条件：若两组极端行的补集中各能找到一个保持张成空间、并使加权梯度和为零的小子集，同一风险上界仍成立。对任意数据，如何在选样预算内同时满足这两个条件仍未解决。

- 补充论文用 Gale 图表示残差空间。在一个支撑面上，按行列式平方选择插值主元，可以控制该面的损失贡献。由此证明 $N=d+3$ 的秩条件结果，并给出任意 $N$ 下的充分条件，包括 Gale 多面体具有两个互不相交的面、边界观测只落在顶点的单纯形，以及三个顶点各只出现一次的三角形。几何条件一般要求观测的非平凡残差坐标非零，$N=d+3$ 的结论包含有零坐标的残差。[英文补充证明](paper/extension.md)

## English

The first paper proves the conjectured worst-case risk ratio over datasets of at most $d+2$ observations, including rank-deficient designs. It gives necessary equality conditions and proves exact selection under a general-position condition at arbitrary sample size. The companion paper proves the upper bound for $N=d+3$ whenever deleting any two design rows preserves full column rank. It also derives geometric sufficient conditions for arbitrary $N$ by interpolation on facets of the Gale polytope. The unrestricted worst-case upper bound remains open.

[Original English proof](paper/proof.md) · [English companion proof](paper/extension.md) · [Original verification output](verification/output.txt) · [Facet verification output](verification/facets-output.txt)

从本目录运行下列指令复核。Python 脚本核验斜率分组和加权正规方程。JavaScript 脚本用整数运算核验 900 组支撑面矩阵和 12,900 对可逆插值主元。一般维度的结论见英文证明。

Run the following commands from the repository root. The Python script checks the original examples and loss identities. The JavaScript script checks 900 facet matrices and 12,900 nonsingular pivot pairs using exact integer arithmetic.

~~~sh
python3 verification/check.py
node verification/check-facets.js
~~~

## 文献

- Hanneke、Moran、Shlimovich 和 Yehudayoff 提出有限数据上的加权回归选样问题。[COLT 2025](https://proceedings.mlr.press/v291/hanneke25e.html)
- Zhang 的猜想 7.2 给出一般预算的谐和公式，附录 C 给出分块锐例，附录 G.5 处理满足两个回路子空间覆盖条件的数据。[论文 v2](https://arxiv.org/pdf/2608.28007)
- Liu 和 Wang 的预印本给出较高预算区间及 $(d,n)=(5,6)$ 的无样本数限制结果。这里 $n$ 是保留预算，$N$ 是原始样本数。[论文](https://arxiv.org/abs/2610.00101)
