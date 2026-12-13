# 64　位相を揃える世界と、法を追加する費用

前二章で $e^{N^{1-\rho}}$ まで進めた。目標を $e^{\alpha N}$、$\alpha>0$ 固定に上げる。第61章で $N^\epsilon$ の損失となった原因は、桁数の対数に比例する個数の段で、各々定数倍の誤差を許したことだった。

そこで、連続量の系を一つ導入する。桁 $j$ は周期 $2^{-j}$ の波であり、その波を強くすると、他の波の周期と競合する可能性がある。法を一つ追加したときの増加率を測ると、波のどれを強くしてもその比率が下がる。この単調性によって、既にある小さい法への偏りを二重に数えずに大きい法を調べられる。

## 64.1　円上の相互作用

$\lambda_j\ge0$ とし
$$
 g_{\boldsymbol\lambda}(x)=\exp\left(-\sum_j\lambda_j(1-\cos(2\pi 2^jx))\right),
 \quad
 G_{\boldsymbol\lambda}(r)=\sum_{b\bmod r}g_{\boldsymbol\lambda}(b/r),
 \quad
 K_{\boldsymbol\lambda,r}(z)=
 \frac{\sum_{b\bmod r} g_{\boldsymbol\lambda}(z+b/r)}
 {G_{\boldsymbol\lambda}(r)}.
 \tag{511}
$$
$\lambda_j=\lambda$ が $j\in J$、他が零のとき $g_{J,\lambda},G_{J,\lambda},K_{J,\lambda,r}$ とも書く。$r$ は奇数、1 でもよい。$z$ は円上の任意の点。基本比較は
$$
 8D_J(x)\le\sum_{j\in J}(1-\cos(2\pi 2^jx))\le 2\pi^2 D_J(x).
 \tag{512}
$$

**補題64a.** $K_{\boldsymbol\lambda,r}(z)$ は各 $\lambda_j$ の非増加関数であり
$$
 g_{\boldsymbol\lambda}(z)\le K_{\boldsymbol\lambda,r}(z)\le1.
 \tag{513}
$$

**証明。** $H=\{b/r\bmod1\}$ とし、$C_j(x)=\cos(2\pi2^jx),\ S_j(x)=\sin(2\pi2^jx)$。$\partial_{\lambda_j} K$ に $G^2$ を掛けると
$$
 \sum_{x\in z+H,\,y\in H} g(x)g(y)\{C_j(x)-C_j(y)\}.
$$
$x=u+v,\ y=u-v$ とおく。$u,v\in z/2+H$ を独立に動かせば、$r$ が奇数であるためこの和をちょうど一度ずつ数える。差は $-2S_j(u)S_j(v)$。$g(x)g(y)$ は正の定数を除いて
$$
 \prod_i\exp(2\lambda_i C_i(u)C_i(v)).
$$
指数を冪級数に展開すると、微分は
$$
 -2 e^{-2\sum_i\lambda_i}
 \sum_{\mathbf n\ge0}\left(\prod_i\frac{(2\lambda_i)^{n_i}}{n_i!}\right)
 \left(\sum_{u\in z/2+H} S_j(u)\prod_i C_i(u)^{n_i}\right)^2\le0 .
 \tag{514}
$$
零の強さから出発すると $K=1$ なので上界が従う。下界では $y\in H$ に確率 $g(y)/G$ を置いて $\mathbb E[g(y+z)/g(y)]$ に Jensen を使う。$\mathbb E S_i(y)=0$、$\mathbb E C_i(y)\le1$ なので対数の平均は $\sum_i\lambda_i(C_i(z)-1)\mathbb E C_i(y)\ge\log g(z)$。$\square$

この二乗和の作り方は古典的な強磁性模型の相関不等式と共通する。ここで必要なのはずらした二つの有限格子の比に対する形で、(514) がそれを直接証明している。

## 64.2　ある法を残したまま次の素数を数える

互いに素な $r,p$ について
$$
 \frac{G_{J,\lambda}(rp)}{G_{J,\lambda}(r)}
 =\sum_{b\bmod p} K_{J,\lambda,r}(b/p).
 \tag{515}
$$
中の $b=0$ は 1。本章の操作は小さい素因数を既に持つ $r$ を固定して、この式の右辺を扱うことである。

**補題64b.** $\delta>0,\ 0<a_1\le\lambda\le a_2$ は固定範囲。$|J|\ge\delta M$、$J\subset[0,M)$、$I=\{p:e^m<p\le e^{2m}\}$、$m\ge1$ とする。十分大きい定数 $C=C_{\delta,a_1,a_2}$ について $M\ge C(\log r+2m)$ なら
$$
 \sum_{p\in I,\ p\nmid r}\frac1p
 \frac{G_{J,\lambda}(rp)}{G_{J,\lambda}(r)}\ll_{\delta,a_1,a_2}\frac M m .
 \tag{516}
$$
$J$ をより長い桁集合の密な窓とした場合、長い桁集合での同じ和にもこの上界が使える。(513) の単調性と (515) による。窓を下に移すと分子の添字が置換される。

**証明。** $P_j^+,P_j^-$ をそれぞれ平均 $\lambda/2$ の独立な Poisson 変数とし、$D=\sum_{j\in J}2^j(P_j^+-P_j^-)$ とする。特性関数が (511) なので
$$
 G_{J,\lambda}(r)=r\Pr(r\mid D)\ge1.
$$
従って (516) 左辺は $r\mid D$ の下で $D$ を割る $I$ 内の素数の平均個数である。$D=0$ の確率は $\le((1+e^{-2a_1})/2)^{|J|}$。下位から順に、$D=0$ なら各自由桁の係数の偶奇が下の係数から指定され、指定した偶奇が出る確率がこの底以下となる。ゆえに条件つきでの零の寄与は $e^{2m} r ((1+e^{-2a_1})/2)^{\delta M}\le1$。非零のとき個数は $\le(\log |D|)/m$ である。$\mathbb E|D|\le a_2 2^M$、$\Pr(r\mid D)\ge1/r$ と対数の凹性から
$$
 \mathbb E(\log(1+|D|)\mid r\mid D)\le\log(1+r a_2 2^M)=O(M).
$$
これで (516) を得る。$\square$

この評価では $G(r)$ そのものが大きい場合にも比が一様に抑えられる。窓を選んで小さくするとき、分子だけを比べて分母を元のままにする操作ではこの性質が失われる。
