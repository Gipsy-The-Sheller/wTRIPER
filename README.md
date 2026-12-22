# wTRIPER

Rooted species-tree inference from rooted-triplet (three-taxon) site-pattern concordance.
Draft implementation; work in progress.

## Layout

- `src/wtriper/data.hpp` — `SharedConstDataT` / `Element` chunked site-count data and `readAlignment` (FASTA / Phylip / file list)
- `src/wtriper/score.hpp` — `TripletColor` (rooted three-leaf stepwise score; satisfies ASTER2's `STEPWISE_COLORABLE` and plugs into `StepwiseColorPlacement`)
- `src/wtriper/support.hpp` — one-pass postorder DP for rooted-triplet concordance / discordance / support
- `src/wtriper/tcf.hpp` — complete tCF1/tCF2/tCF3 annotation, NEXUS writer, ASTRAL-style blob/polytomy contraction, signed gene-flow direction (tCF2 − tCF3)
- `src/wtriper/culength.hpp` — local-sister tripartition tCF → coalescent-unit (CU) branch lengths and species-tree substitution-unit (SU, $\Delta=\theta x/2=3\kappa x/4$) branch lengths, with NEXUS/Newick writers
- `src/wtriper/triper_net.hpp` — experimental TRIPER_NET: level-1 reticulation detection from asymmetric rooted-triplet votes (excess-pair / clade-pair scoring)
- `src/wtriper/weights.hpp` — vertical (site/rate) and horizontal (triplet) weighting functions
- `src/wtriper/triplets.hpp` — pre-counted rooted triplets + triplet-multiplier injection (`treeScoreFromPrecounted`)
- `src/wtriper/root_move.hpp` — `UnrootedView` + `BigPulleyMove` (geometric-decay root-reset operator)
- `src/main.cpp` — minimal smoke-test driver
- `third_party/aster2/` — headers copied from ASTER2 (AnnotatedBinaryTree, AlignmentParser, stepwise colorable placement, thread pool)
- `bench/bench_wtriper.cpp` — minimal wTRIPER benchmark driver (random-order placement starts + root-position refinement)
- `bench/run_bench.py` — SimPhy + AliSim(HKY) simulation and wTRIPER vs CASTER-site benchmark harness
- `bench/compare_su_local.py` — local 49-rep TRIPER (rooted-triplet Fourier) vs CASTER-site per-branch SU comparison and scatter plot
- `tests/tiny.fa` — tiny smoke-test alignment

## Build

```sh
g++ -std=c++20 -O2 -static -pthread -I third_party/aster2 -I src src/main.cpp -o bin/wtriper
```

(`-static` is needed on Windows/MinGW to avoid mixing the compiler's libstdc++ with Git's DLL.)

## Benchmark driver

```sh
g++ -std=c++20 -Ofast -march=native -static -pthread -I third_party/aster2 -I src \
    bench/bench_wtriper.cpp -o bench/bench_wtriper
```

## 枝长估计：CU 与 SU

### 1. Coalescent-unit（CU）枝长

`src/wtriper/culength.hpp` 中的 `estimateCULengths(tree, data, useSiteWeights)` 对每个非根内部节点 $v$ 使用局部 sister tripartition：

$$
A = \mathrm{leaves}(\mathrm{left}(v)),\quad
B = \mathrm{leaves}(\mathrm{right}(v)),\quad
C = \mathrm{leaves}(\mathrm{sibling}(v)).
$$

对任意 $a\in A,b\in B,c\in C$，诱导 rooted triplet 满足 $\mathrm{LCA}(a,b)=v$、$\mathrm{LCA}(a,b,c)=\mathrm{parent}(v)$，因此其内部枝恰好是边 $e=(v,\mathrm{parent}(v))$，长度为 $\Delta_e$（溯祖单位 $x_e=2\Delta_e/\theta$）。纯 MSC + JC69 下（基因树 CF 或经替换修正后的 CF）：

$$
\mathrm{tCF}_1 = 1-\frac{2}{3}e^{-x_e},\qquad
\mathrm{tCF}_2=\mathrm{tCF}_3=\frac{1}{3}e^{-x_e}.
$$

对每个节点统计局部票数 $N_1,N_2,N_3$（$N=N_1+N_2+N_3$），则

$$
\hat q = e^{-\hat x_e} = \frac{3(N_2+N_3)}{2N}
= \frac{3}{2}(1-\mathrm{tCF}_1),
$$

$$
\hat x_e = -\ln \hat q
= -\ln\left(\frac{3(N_2+N_3)}{2N}\right).
$$

若 $\hat q\le 0$，令 $\hat x_e=+\infty$；若 $\hat q\ge 1$（边界采样噪声），钳制到 $\hat x_e=0$。局部三划分只覆盖内部边；pendant 边与根上方没有对应的局部 tripartition 估计。

### 2. 物种树 substitution-unit（SU）枝长

物种树的 SU 枝长定义为用每位点替换数作为时间代理量衡量的物种枝长：

$$
\Delta_e=\mu(t_{\mathrm{parent}(v)}-t_v),\qquad
x_e=\frac{2\Delta_e}{\theta}
\quad\Longrightarrow\quad
\Delta_e=\frac{\theta}{2}x_e=\frac{3\kappa}{4}x_e,
$$

其中

$$
\kappa=\frac{\gamma}{\lambda_2}=\frac{2\theta}{3}
\quad(\text{JC69},\ \gamma=4/3,\ \lambda_2=2/\theta).
$$

注意这与“该物种枝区间内的平均基因树/谱系总长度”不同；后者是

$$
\mathbb{E}[\ell_e]
=\Delta_e+\frac{1-e^{-x_e}}{\lambda_2}
=\frac{\theta}{2}\left(x_e+1-e^{-x_e}\right),
$$

其导数为 $\partial\mathbb{E}[\ell_e]/\partial x_e
=\frac{\theta}{2}(1+e^{-x_e})$，而物种树 SU 的导数是
$\partial\Delta_e/\partial x_e=\theta/2$。本项目的 SU 输出采用物种树 $\Delta_e$ 口径。

实现与接口：

- `estimateSULengths(tree, data, kappa, useSiteWeights)`
  先计算 local CU，再调用 `annotateSULengths`；
- `annotateSULengths(tree, cu, kappa)`
  将已有 local CU 结果转换为 SU，并对 $\kappa\le 0$ 或非有限值抛异常；
- 节点属性：`SU_length`、`SU_kappa`、`SU_q`、`SU_tCF1/2/3`、`SU_total`；
- `treeToNewickSU` / `treeToNexusSU`
  在内部边上输出 `:SU`，注释中保留 `tCF1/2/3`、`CU` 与 `SU`；
- `src/main.cpp` 支持 `wtriper <alignment> [kappa]`，提供 $\kappa$ 时同时输出 CU 与 SU 的 NEXUS 树。

当前 `estimateSULengths` 使用的 $x_e$ 仍来自 raw site-level local tCF，属于有效 CU 长度；由于替换会衰减 site tCF（见附录 A），它尚未包含替换衰减修正。要做严格 SU 校准，需要把衰减修正后的 $x_e$ 传入 `annotateSULengths`，或直接由局部三划分的完整 site-pattern 类做矩反演。`bench/compare_su_local.py` 给出了后者在本地 49 reps 上的实现：对每个 local tripartition 聚合 $L_1,L_2,L_3,L_4$ 四类位点模式，在 JC69 下解出 $M_1,M_2$（由 $L_2,L_3,L_4$ 的三个线性方程），再用

$$
\Delta_{\mathrm{Fourier}}
=\frac{\ln M_1-\ln M_2}{2\gamma}
$$

得到 SU 枝长，并与 ASTER 的 `caster-site_branchlength_experimental.exe` 的逐枝 SU 在 343 条内部枝上比较（49 reps，剔除 `RF=2` 的 rep037）：Pearson $r=0.99992$，斜率 $1.039$，RMSE $=0.00298$。

## Level-1 网络推断与 TRIPER_NET

`src/wtriper/triper_net.hpp` 中的 `inferTriperNet(tree, data, opt)` 是实验性的 level-1 网状演化检测器，基本信号来自 rooted-triplet CF 的不对称：

$$
\delta = \mathrm{tCF}_2-\mathrm{tCF}_3,\qquad
Z = \frac{N_2-N_3}{\sqrt{\sum_{\text{site}}[\mathrm{sw}(n_{2,\text{site}}-n_{3,\text{site}})]^2}},
$$

其中 `tcf.hpp` 的 `computeTripletCF` 已对每个非根内部节点计算完整的 `tCF1/tCF2/tCF3`、`delta`、`z` 和方向标签 `GF_dir`（`L-O`、`R-O` 或 `none`）；`BlobOptions` 可把 `tCF1 < minTCF1` 或 $|Z|>\mathrm{asymZ}$ 的节点收缩为 ASTRAL 风格的 blob/polytomy。

TRIPER_NET 的最小 heuristic 流程：

1. 用 `buildPrecountedTriplets` 预统计所有无序三元组的三路 rooted-triplet 票数；
2. 对每个三元组，由物种树叶节点 LCA 深度确定物种树显示的拓扑；比较另外两个 discordant 拓扑的票数差
   $$
   \Delta_{abc}=\frac{|q_{d_1}-q_{d_2}|}{q_0+q_1+q_2},\qquad
   Z_{abc}=\frac{|q_{d_1}-q_{d_2}|}{\sqrt{Q_{d_1}+Q_{d_2}}},
   $$
   其中 $Q_i$ 是 `PrecountedTriplets::voteSquares` 中拓扑 $i$ 的平方 site 权重和（unit weights 时 $Q_i=q_i$）。超过 `minAbsDelta`、`minZ`、`minTotal` 的三元组保留，其超额拓扑的 cherry 对记为 `{x,y}`；
3. 枚举物种树中所有互不相交的 clade 对 $(A,B)$，对每个 clade 对累加满足“超额 cherry 对跨 $A,B$，且第三个分类单元在 $A\cup B$ 外”的三元组的 $\Delta_{abc}$；并列时取总 clade 大小较小者；
4. 返回最佳 clade 对 `cladeA/cladeB`、支持三元组列表、`nSupport`、`score` 和 `meanAbsDelta`，可用 `triperNetReport` 打印。

已知限制：这是启发式而非已校准的 NANUQ/NANUQ+ 检验；一次只定位一个最高的 level-1 reticulation（矩形）；最坏复杂度为 $O(n^5)$；$Z$ 使用位点级方差代理，假设位点近似独立（强连锁/重组块下需 block bootstrap 或有效样本量校正）；替换/碱基频率不对称也可能导致 $\mathrm{tCF}_2\ne\mathrm{tCF}_3$，因此 `TRIPER_NET` 的检出应结合 `tCF` 注释、blob 收缩与显著性阈值一起解释。

## License

GNU Affero General Public License v3.0 (AGPL-3.0) — see `LICENSE`.
This project reuses code from ASTER2 (https://github.com/chaoszhang/aster2), which is licensed under AGPL-3.0.


---

# 附录：推导笔记

本附录记录两条核心推导：（A）JC69 + MSC 下三叶 rooted triplet 的位点模式分布，以及为何**三个 rooted triplet 的分布差异只由 $\tau_1$ 成分承载**；（B）横向/纵向加权的统计依据。

## A. JC69 下三个 rooted triplet 的分布差异只来自 $\tau_1$

### A.1 记号与单点 JC69 模式概率

对 JC69，令 $P(t)$ 为时间 $t$（单位：每位点期望替换数）的转移矩阵，$\gamma=4/3$，记

$$
d(t)=p_0(t)-p_1(t)=e^{-\gamma t},\qquad
p_1(t)=\frac{1-d(t)}{4},\qquad
d(t_1+t_2)=d(t_1)d(t_2).
$$

考虑三个分类群 $A,B,C$，物种树 $((A,B),C)$。固定一个标记历史（一棵有根基因树及其溯祖时间）$(\tau_1,\tau_2)$，其中 $\tau_1<\tau_2$ 分别是第一次、第二次溯祖时间。记

$$
a=e^{-\gamma\tau_1},\qquad
b=e^{-\gamma(\tau_2-\tau_1)},\qquad
c=ab^2=e^{-\gamma(2\tau_2-\tau_1)},
$$

并定义三个 Fourier 矩

$$
M_1=a^2=e^{-2\gamma\tau_1},\qquad
M_2=ac=e^{-2\gamma\tau_2},\qquad
M_3=a^2c=e^{-\gamma(\tau_1+2\tau_2)}.
$$

一个位点的 64 个有序模式按 A,B,C 的等价关系分为四类：
$L_1$：全同（AAA，4 格）；
$L_2$：外群异（AAB 型，$A=B\ne C$，12 格）；
$L_3$：cherry 内异（ABA/ABB 型，24 格）；
$L_4$：全异（ABC，24 格）。
由 Klein 四元群上的 Hadamard 反演，每个具体模式的概率为

$$
\begin{aligned}
64L_1 &= 1+6M_2+3M_1+6M_3, &
64L_2 &= 1-2M_2+3M_1-2M_3,\\
64L_3 &= 1+2M_2-M_1-2M_3, &
64L_4 &= 1-2M_2-M_1+2M_3,
\end{aligned}
$$

且归一化 $4L_1+12L_2+24L_3+24L_4=1$ 自动成立。两类“两同一异”模式之差为

$$
\boxed{\,L_2-L_3=\frac{M_1-M_2}{16}
      =\frac{e^{-2\gamma\tau_1}-e^{-2\gamma\tau_2}}{16}\, }.
$$

由于 $\tau_1<\tau_2$，有 $L_2-L_3>0$：位点模式对“哪一个 pair 是 cherry”带有正的方向性偏斜。注意 $\tau_1$ 实际上通过 $M_1$ 和 $M_3$ 进入**全部四类** $L_i$（不是只进入 $L_2,L_3$）；但在四个矩里，只有 $M_1$（$\tau_1$）携带“哪一对先溯祖”的拓扑信息，$M_2$（$\tau_2$）与“哪一对先溯祖”无关。

### A.2 MSC 下的 $(\tau_1,\tau_2)$ 分布：只有 $\tau_1$ 的辨识带区分三棵 triplet

物种树 $((A,B),C)$ 的种化时间（用突变尺度表示）为

$$
s=\mu t_{AB},\qquad r=\mu t_{ABC},\qquad \Delta=r-s>0,
$$

令 $\theta=4N\mu$，Kingman 溯祖下 $k$ 条谱系的合并速率为 $\lambda_k=\binom{k}{2}\cdot 2/\theta$，即

$$
\lambda_2=\frac{2}{\theta},\qquad \lambda_3=\frac{6}{\theta}=3\lambda_2,\qquad
x=\lambda_2\Delta=\frac{2\Delta}{\theta},\qquad q=e^{-x},
$$

并记无量纲耦合

$$
\kappa=\frac{\gamma}{\lambda_2}=\frac{2\theta}{3}.
$$

按第一次溯祖发生在 $\tau_{ABC}=r$ 之前还是之后，把标记历史拆成四类（$A=1-q$，$B=q/3$，$A+3B=1$）：

| 分量 | 质量 | 拓扑 | $(\tau_1,\tau_2)$ 分布 |
|---|---|---|---|
| $C_1$ | $1-q$ | 真树 $AB\|C$ | $\tau_1=s+U,\ U\sim\mathrm{Exp}(\lambda_2)\mid U<\Delta$；$\tau_2=r+V,\ V\sim\mathrm{Exp}(\lambda_2)$，独立 |
| $C_2$ | $q/3$ | $AB\|C$（深溯祖） | $\tau_1=r+W_3,\ W_3\sim\mathrm{Exp}(\lambda_3)$；$\tau_2=\tau_1+W_2,\ W_2\sim\mathrm{Exp}(\lambda_2)$ |
| $D_1$ | $q/3$ | 少数树之一 | 与 $C_2$ **完全同律** |
| $D_2$ | $q/3$ | 另一少数树 | 与 $C_2$ **完全同律** |

因此三个 rooted triplet 的拓扑概率分别是

$$
p_c=1-\frac{2}{3}q,\qquad p_d=\frac{1}{3}q,\qquad p_c-p_d=1-q.
$$

关键结论是：

> **在三个 rooted triplet 的 $(\tau_1,\tau_2)$ 分布中，唯一不相同的是 $\tau_1$ 的“辨识带”成分 $C_1$（$s<\tau_1<r$）。** 带外的 $C_2,D_1,D_2$ 三个分量不仅 $(\tau_1,\tau_2)$ 分布完全相同，而且在三棵拓扑之间等概率（每个 $q/3$）；$\tau_2\mid\tau_1$ 的分布对三棵拓扑也完全相同。

等价地：$\tau_1<r$ 时拓扑几乎必然是真树；$\tau_1>r$ 时拓扑在三个 rooted triplet 之间均匀分布。用 $M_1,M_2$ 的语言说，$M_2=e^{-2\gamma\tau_2}$ 只依赖 $\tau_2$，与拓扑无关；**拓扑可辨识的部分完全来自 $\tau_1$ 的截断带（$M_1$）**。这正是固定历史下 $L_2-L_3=(M_1-M_2)/16$ 在 MSC 混合后仍然产生单侧偏斜的来源。

### A.3 对溯祖时间积分：true triplet 的严格正裕度

在 $C_1$ 上，$U\sim\mathrm{Exp}(\lambda_2)$ 截断于 $U<\Delta$。对 $m>0$（令 $\kappa=\gamma/\lambda_2$）有截断指数矩

$$
\mathbb E\!\left[e^{-m\gamma U}\mid U<\Delta\right]
=\frac{1}{1+m\kappa}\,\frac{1-q^{1+m\kappa}}{1-q},
\qquad
\mathbb E\!\left[e^{-m\gamma V}\right]=\frac{1}{1+m\kappa}.
$$

取 $m=2$，并代入 $\tau_1=s+U$、$\tau_2=r+V=s+\Delta+V$：

$$
\begin{aligned}
M_1^{C_1}&=\frac{e^{-2\gamma s}}{1+2\kappa}\frac{1-q^{1+2\kappa}}{1-q},\\
M_2^{C_1}&=\frac{e^{-2\gamma(s+\Delta)}}{1+2\kappa}
           =\frac{e^{-2\gamma s}q^{2\kappa}}{1+2\kappa}
           \qquad(\text{因 }e^{-2\gamma\Delta}=q^{2\kappa}).
\end{aligned}
$$

于是

$$
\begin{aligned}
(1-q)\left(M_1^{C_1}-M_2^{C_1}\right)
&=\frac{e^{-2\gamma s}}{1+2\kappa}
  \left[(1-q^{1+2\kappa})-(1-q)q^{2\kappa}\right]\\
&=\frac{e^{-2\gamma s}(1-q^{2\kappa})}{1+2\kappa},
\end{aligned}
$$

其中用到了 $q^{1+2\kappa}=q\cdot q^{2\kappa}$。带外三个分量 $C_2,D_1,D_2$ 在真树与两个少数树之间逐项抵消，因此真树与任一少数树的期望投票差为

$$
\boxed{\;
p_C-p_A
=\frac{(1-q)\left(M_1^{C_1}-M_2^{C_1}\right)}{16}
=\frac{e^{-2\gamma s}\left(1-e^{-2\gamma\Delta}\right)}{16(1+2\kappa)}
=\frac{3\,e^{-8s/3}\left(1-e^{-8\Delta/3}\right)}{16\,(3+4\theta)}
\; } .
$$

其中最后一步用了 $\gamma=4/3$、$\kappa=2\theta/3$ 与 $1+2\kappa=(3+4\theta)/3$。

这个量在所有非退化参数下**严格为正**：
* $\Delta=0$（星状物种树）时为零；
* $s\to\infty$（共享茎饱和）或 $\theta\to\infty$（$\kappa\to\infty$）时趋于零。
也就是说，三分类群下 rooted triplet 的 concordance 没有 anomaly zone；这为 wTRIPER 的打分与一致性提供了直接的代数保证。若某个位点带有速率乘子 $r>0$（替换速率按 $r$ 缩放），只需作替换 $s\to rs$、$\Delta\to r\Delta$、$\kappa\to r\kappa$，仍有

$$
\delta(r):=p_C(r)-p_A(r)
=\frac{e^{-2\gamma r s}\left(1-e^{-2\gamma r\Delta}\right)}{16(1+2r\kappa)}>0
\qquad(\forall r>0).
$$

## B. 加权的依据：线性泛函、有限样本功效与一致性

### B.1 线性统计量与非中心性

把位点模式的经验分布记为 $\hat P$，真分布为 $P$。任意线性统计量

$$
T(\hat P)=\sum_s \phi(s)\hat P(s)
$$

有

$$
\mu(P)=\sum_s\phi(s)P(s),\qquad
\sigma^2(P)=\sum_s\phi(s)^2P(s)-\mu(P)^2,\qquad
\sqrt L\,(T-\mu)\;\Rightarrow\;\mathcal N(0,\sigma^2),
$$

有限样本恢复边界为

$$
\mu_m(P)\sqrt L=z\,\sigma_m(P),\qquad z=\Phi^{-1}(1-\alpha/2),
$$

功效是 $\Phi\!\left(\mu_m\sqrt L/\sigma_m-z\right)$ 的单调函数。因此“好的权重”在统计上应当最大化标准化裕度 $\mu\sqrt L/\sigma$，而不是凭直觉抑制方差大或熵高的位点。

对一类简单但核心的情形：设每位点给出 triplet 投票差 $Z_j\in\{+1,-1,0\}$，$\mathbb E[Z_j]=\delta_j$，$\operatorname{Var}(Z_j)=v_j$。按位点/triplet 权重 $w$ 合并得到 $T_w=\frac1L\sum_\ell w_\ell Z_\ell$，则

$$
\mathrm{SNR}_w^2
=\frac{L\,(\mathbb E[w\delta])^2}{\mathbb E[w^2 v]}
\;\le\;
L\,\mathbb E\!\left[\frac{\delta^2}{v}\right],
$$

Cauchy–Schwarz 取等号当且仅当

$$
\boxed{\;w^*\propto \frac{\delta}{v}\;}
$$

即 matched-filter / inverse-variance（Fisher）权重。

### B.2 纵向（位点/速率）权重

由 A.3，每个位点速率 $r>0$ 上有 $\delta(r)>0$。因此任何只依赖速率（或条件独立于投票方向的协变量）的非负位点权重 $w(r)\ge0$ 都保持一致性：

$$
\delta_w=\frac{\mathbb E_f[w(R)\delta(R)]}{\mathbb E_f[w(R)]}>0,
$$

其中 $f$ 是速率分布。权重的选择只改变有限 $L$ 功效：由 B.1，最优纵向权重为

$$
w^*(r)\propto\frac{\delta(r)}{v(r)},
$$

每位点对最大非中心性的贡献是

$$
g(r)=\frac{\delta(r)^2}{v(r)}.
$$

由于 $\delta(r)$ 在 $r\to0$（几乎没有信息位点）和 $r\to\infty$（多重击中洗平）两端都趋于零，$g(r)$ 在中间单峰；所以“对高熵位点简单降权”不是正确的理论依据，正确的依据是 Fisher 信息权重。熵和平均 Hamming 只能作为一维速率代理。

关于这两个代理的精确性质（参见 sysbio 手稿 site-pattern 分解）：

$$
\bar H=\sum_{\lambda} h_\lambda P_\lambda,\qquad
\bar p=\frac{1}{\binom{N}{2}}\sum_{\lambda} v_\lambda P_\lambda,
$$

其中

$$
h(\lambda)=-\sum_k\frac{n_k}{N}\ln\frac{n_k}{N},\qquad
v(\lambda)=\binom{N}{2}-\sum_k\binom{n_k}{2}.
$$

二者是同一个位点模式分布的**不同**线性泛函：$h_\lambda$ 与 $v_\lambda$ 不成比例（相邻斜率不为常数），只是 $\Sigma$-内积下高度对齐（相关系数 0.98–0.999）。它们都是 **label-blind** 的（只依赖各碱基计数分割 $\lambda\vdash N$，对列内 taxa 置换不变），因此不能携带拓扑方向，只能作为速率代理；而且速率 $r$ 与溯祖时间只以乘积 $r\tau$ 进入单列模式分布，高熵列 = 快位点 $\cup$ 深溯祖，二者不可分离，这解释了为什么纵向权重主要用来提高功效，而不能作为独立的一致性来源。若用模式类（而不是真实速率）来分箱，还需检查重加权后的裕度为正（admissible cone，类似 CASTER 的 $w_3\ge-1/2$ 约束）。

### B.3 横向（triplet）权重与两个注入点

MRTSST 是候选树之间的相对目标，因此横向权重可以注入在两个不同位置（改变的对象不同，但对候选树都是相对目标）：

1. **rooted triple concordance 计算内部**（位点/pattern 权重）：直接改变每个 triplet 的投票估计 $x_{abc}^{t}$；纵向权重与 pattern-class 权重属于这一层。
2. **预统计 triplets 的乘数**：先预统计 $x_{abc}^{t}$，再乘 per-triplet 权重 $w_{abc}$：

$$
\mathrm{Score}_w(T)=\sum_{\{a,b,c\}} w_{abc}\,x_{abc}^{\,T|_{\{a,b,c\}}}.
$$

   $w_{abc}$ 不改变单个 triplet 内部的三路票比，只在 triplet 之间重新分配权重；且可在比对扫描结束后注入，使搜索阶段与 $L$ 解耦。

**一致性条件.** 设 $T_{\mathrm{true}}$ 是真物种树，$w_j\ge 0$ 为不依赖候选树拓扑方向的外生权重（或数据依赖但 $\hat w_j\to w_j^{\mathrm{opt}}>0$，并且用交叉拟合使权重与打分噪声独立）。对任意 $T\ne T_{\mathrm{true}}$，至少存在一个 rooted triplet $j$，使得 $T(j)\ne T_{\mathrm{true}}(j)$。令 $p_C(j)$ 是该 triplet 上真树拓扑的期望投票率，$p_{T(j)}(j)$ 是 $T$ 所显示的少数拓扑的期望投票率，并记

$$
\delta_j = p_C(j) - p_{T(j)}(j) > 0
$$

（由 A.3 的 JC69+MSC 正性裕度）。若在差异 triplet 中至少有一个 $w_j>0$（通常取所有 $w_j>0$），则

$$
\mathbb{E}[\mathrm{Score}_w(T_{\mathrm{true}})-\mathrm{Score}_w(T)]
= \sum_{j:\,T(j)\ne T_{\mathrm{true}}(j)} w_j \delta_j > 0 .
$$

所以**在差异 triplet 上具有正权重的非负外生横向 triplet 权重保持一致性**；权重只影响有限 $L$ 的功效，不改变总体 argmax。由 B.1，若 triplet 相互独立，最优权重为

$$
w_j^{\mathrm{opt}}\propto\frac{\delta_j}{\sigma_j^2},
\qquad
\sigma_j^2=p_C+p_A-\delta_j^2,
$$

最大总非中心性为 $\sum_j \delta_j^2/\sigma_j^2$；若 triplet 共享位点而相关，精确最优解为 $w\propto\Sigma_{\rm vote}^{-1}\mu$，其中 $\Sigma_{\rm vote}$ 是各 triplet 投票泛函的协方差阵（可由 64 个位点模式求和精确计算）。

实践中的对称 $Z^2$ 权重

$$
w_j=L_{\rm eff}\,
\frac{\left(q_{\max}-\tfrac12(q_{\rm other1}+q_{\rm other2})\right)^2}
     {q_{\rm other1}+q_{\rm other2}}
$$

对三个 rooted 拓扑标签置换对称（因此不依赖“哪个拓扑胜出”），在远离退化边界时极限为正，作为重要性权重仍是一致估计；但它是对最大非中心性贡献 $\delta_j^2/\sigma_j^2$ 的估计，而不是精确 matched-filter 权重 $w\propto\delta/\sigma^2$。若 $w_j$ 由同一批数据估计，应作样本劈分或交叉拟合，避免权重与得分噪声耦合破坏有限样本校准。

**关于“逼近 triplet 真实分布律”.** MSC 下真实 rooted triplet 律是

$$
\pi_j=(\pi_c,\pi_d,\pi_d),\qquad
\pi_c=1-\frac{2}{3}e^{-x_j},\qquad
\pi_d=\frac{1}{3}e^{-x_j}.
$$

观测到的位点投票律是真实律经过 JC69+MSC 的正性收缩（channel）：

$$
p_C-p_A=\lambda_j(r)\,(\pi_c-\pi_d),\qquad \lambda_j(r)>0.
$$

收缩因子 $\lambda_j(r)$ 只压缩不对称幅度、不改变符号，因此任何正权重的保序性（一致性）不受影响；但**光靠权重不能去卷积回 $\pi$ 本身**。若要真正逼近 $\pi$，需要用 $\lambda_j$（由 $\rho,\kappa$ 的闭式或速率分箱外推到 $r\to0$）去卷积，或直接用模型似然（加权 MP-EST 伪似然 / 加权 MaxRTC）替代原始投票统计。

### B.4 小结

* 纵向权重（位点/速率）与横向权重（triplet）都可以在不破坏一致性的前提下注入；前者改变 $x_{abc}^{t}$ 本身，后者只对预统计 $x_{abc}^{t}$ 乘 $w_{abc}$。
* 一致性只看总体裕度 $\delta>0$；权重的作用是最大化有限样本非中心性 $\mu\sqrt L/\sigma$。
* 最优权重是 Fisher / matched-filter 形式（纵向 $w(r)\propto\delta(r)/v(r)$，横向 $w_j\propto\delta_j/\sigma_j^2$）；熵与平均 Hamming 只是 label-blind 的速率代理，不能替代 Fisher 权重。
* 数据依赖权重需要外生性/交叉拟合；若只追求一致性，任意非负外生权重均已足够。
