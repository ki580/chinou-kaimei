# 75　観測が強く拘束する素数を切り分ける

第74章の $J',z,H,\kappa$ を用いる。第64章と同じく、内部に補助的な粒子数の変数を持つ世界で考える。偶数の法を使う観測があるため、(513) の単調性は用いない。$P_\lambda,K_{H,\lambda}$ は (582) のもの。$\lambda_0/2\le\lambda\le\lambda_0$。

## 75.1　窓ごとの整数

$U$ は連続する桁の窓、$I=J'\cap U$、$H_I$ は $H$ の座標射影とする。$H_I$ の上でも (582) を同様に定義する。全座標を使う場合も含めて
$$
 g_\lambda(w)\le K_{H_I,\lambda}(w)\le1,\qquad
 P_\lambda(H_I)\ge P_\lambda(H)\gg_B \kappa .
 \tag{586}
$$
下界は (513) の Jensen の議論と Haar 測度の対称性、$P$ の比較は桁を除くことによる。上界を含めて次の表示が役に立つ。

各 $j\in I$ で独立に $a_j=P_j^+-P_j^-$、$P_j^\pm$ は平均 $\lambda/2$ の独立な Poisson 変数とする。
$$
 D_I=\sum_{j\in I}2^{j-\min U}a_j,\qquad
 E_I=\{a\cdot h=0\bmod 1\quad(\forall h\in H_I)\}.
$$
$g_\lambda$ はこのベクトル $a$ の特性関数だから
$$
 P_\lambda(H_I)=\Pr(E_I),\qquad
 K_{H_I,\lambda}(w)=\mathbb E(e(w\cdot a)\mid E_I).
 \tag{587}
$$
右辺は非負の実数である。$z_I$ は元の桁の $2^j$ の列。このとき奇数 $q\ge1$ で
$$
 \frac1q\sum_{b\bmod q}K_{H_I,\lambda}(bz_I/q)
 =\Pr(D_I\equiv0\bmod q\mid E_I).
 \tag{588}
$$
$2^{\min U}$ が可逆なためである。

## 75.2　例外集合の積を抑える

$C_0,A>0$ を任意の固定定数とする。以下 $A$ は係数の上界を表す実数で、観測写像とは別の記号とする。

**補題75.** ある奇素数の集合 $\mathcal E$ が存在し、
$$
 \prod_{p\in\mathcal E}p\le N^{C_1},\qquad
 \sum_{\substack{1<q\le N^{C_0},\ q\ \mathrm{odd}\\p\mid q\Rightarrow p\notin\mathcal E}}
 \frac{A^{\omega(q)}}q
 \sum_{u\bmod q}^{*} K_{H,\lambda}(uz/q)
 \le N^{-1/2+o(1)} .
 \tag{589}
$$
$\lambda$ は固定して集合を作る。$C_1$ は $C_0,B,\delta$ 等の固定定数による。分母に平方因子を許す。この範囲で $q$ によらない**一つの集合**でよい。

**証明。** $M=\lceil C_2\log N\rceil$、$C_2$ は後で十分大きくする。長さ $M$ から $2M$ の互いに素な窓で、残りの桁の密度が $\ge\delta/4$ のものを $t\gg_\delta N/M$ 個採る。窓を一様に選んだ平均を $\mathbb E_I$ と書く。 (586),(587) により $\Pr(E_I)\ge N^{-B-o(1)}$。第64章の偶奇の議論で $\Pr(D_I=0)\le e^{-c_\delta M}$ となる。$\sum_{j\in I}(P_j^++P_j^-)$ が $N$ を越える尾も指数的に小さい。従って $C_2$ を十分大きくすれば
$$
 \Pr(1\le |D_I|\le N^{C_3}\mid E_I)\ge 1-N^{-3C_0-5}
 \tag{590}
$$
となる。$C_3$ は固定。次を定義する。
$$
 U(w)=\mathbb E_I K_{H_I,\lambda}(w_I),\quad
 \mathcal E=\{p\le N^{C_0}\text{ 奇素数}:
       \mathbb E_I \Pr(D_I\equiv0\bmod p\mid E_I)\ge1/2\}.
$$
(590) の良い場合、割り切る異なる素数の対数の和は $\le C_3\log N$。悪い場合を全て足しても $o(1)$ なので (589) の最初が出る。同じく (588) と約数個数の初等上界 $\sum_{q\mid n} A^{\omega(q)}\ll_{\epsilon,A} n^\epsilon$ から
$$
 \sum_{q\le N^{C_0},\ q\ \mathrm{odd}}
 \frac{A^{\omega(q)}}q \sum_{u\bmod q} U(uz/q)\le N^{o(1)} .
 \tag{591}
$$
この約数上界は素因数ごとの $1+Ae$ を $p^{\epsilon e}$ と比較すれば、小さい有限個以外の素数で成り立ち、その有限個も定数倍で済む。

$K_{H,\lambda}(uz/q)>N^{-3C_0-5}$ のとき、ある $h\in H$ で $|[h+uz/q]|^2\le C_4\log N$。分母の下界と (512) から従う。各 $q$ について、この二乗和条件を満たす分子全体を $B_q$ とする。$0\in B_q$。$l=\lfloor c\sqrt{t/\log N}\rfloor$ で $c>0$ は十分小さい固定値。$u\in lB_q$ なら三角不等式である $h\in H$ に対し $|[h+uz/q]|^2\le l^2 C_4\log N$。 (586) と $K$ の平行移動不変性から
$$
 U(uz/q)\ \ge 1-2\pi^2\lambda\,l^2 C_4(\log N)/t\ \ge 9/10 .
 \tag{592}
$$
窓で平均するとき、各座標を高々一度しか数えない。

$q$ に $\mathcal E$ の素因数がないとする。$lB_q$ は非自明な部分群を含まない。含めば素数位数 $p\mid q$ の部分群を含み、その上で (592) を平均すると (588) により $p\in\mathcal E$ となる。従って $lB_q$ の安定化群は自明。Kneser の加法定理から
$$
 |B_q|-1\le (|lB_q|-1)/l
 \le \frac{10}{9l}\sum_{u\bmod q}U(uz/q).
$$
$q>1$ の既約分子は 0 を含まない。(591) と $1/l=N^{-1/2+o(1)}$、閾値以下の $K$ の自明な和を合わせて (589) となる。$\square$

ここで使ったのは個々の窓が共通して良いという主張よりも弱い条件である。分子が和集合を動くたびに良い窓が入れ替わっても、平均した (592) が残る。これにより $q$ の素因数の個数をあらかじめ制限する必要がない。
