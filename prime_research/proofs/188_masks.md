# 188　自由に指定した候補にだけ、多数の素数が出る

小さい素数を全部記録しても大きな区間の素数の位置は一意には決まらない。ここでは位置集合をどのように選んでも、その内部に多くの素数を持ち周囲が空になる平行移動があることを示す。**候補集合が許容である必要も、等間隔である必要もない。**

## 188.1　結果

$L=\log X,\ v=\log L$、$G_+(X)=L v^2\log\log v/(\log v)^2$。$0<\tau,\omega<1/10,\ A\ge1$ を固定する。ある $c>0,\ C>1,\ k_0$ があって、十分大きい全ての $X$ で以下が成り立つ。
$$
 H=\lfloor cG_+(X)\rfloor,\quad q\le L^A,\qquad u\bmod q .
$$
どの整数集合 $\mathcal A\subset[-H,H]$ でも、$k=|\mathcal A|\ge k_0$ かつ $(u+s,q)=1\ (s\in\mathcal A)$ とする。$k,\mathcal A,q,u$ は $X$ と共に変わってよい。

**定理188.** $1\le m\le(1/4-\tau)\log k$ の任意の整数に対し、少なくとも $X^{1-\omega}$ 個の $X<n\le2X,\ n\equiv u\bmod q$ で
$$
 \boxed{\quad
 \mathcal P(n)=\{s\in[-H,H]\cap\mathbb Z:n+s\text{ は素数}\}
       \ \subseteq\ \mathcal A,\qquad
 m\le |\mathcal P(n)|\le Cm .
 \quad}\tag{1112}
$$
従って表に出る素数は全て連続している。特に指定を中央半分に限れば最初と最後の外側は両方とも $\ge H/2$ の間隔がある。どの指定位置が素数になるかは選べず、内部個数を厳密に $m$ ともしていない。

**証明。** 第186章で $\epsilon=\tau/4$、$\zeta=\tau/10$、$\omega$ は半分の値を使う。得られた $\alpha,\delta$ に第187章を $\xi=\tau/4$ で適用する。$\mathcal A\cap\mathcal R$ から $t\ge k^{1-\xi}$ 個残す。$k\le 2H+1$ より、十分大きい $X$ で $t\le L/v^2$ にできる。$k_0$ を増やして $t\ge t_0$ とする。
$$
 \mu=(1+\tau)m\le(1/4-\epsilon)\log t .
$$
(1106) により、この $t$ 点の素数数 $S$ について
$$
 \mathbb E S\ge (1-\zeta)\mu,\quad
 \mathbb E S^2\le (1+\zeta)\mu+C_\epsilon\mu^2,\quad
 \Pr(S\ge m)\ge\frac{(\mathbb E S-m+1)^2}{\mathbb E S^2}\ge b_\tau>0 .
$$
$\Pr(S>Cm)\le (1+\zeta)(1+\tau)/C$ なので $C$ を十分大きく選ぶ。$v^{-5}$ を差し引いても正の定数以上の確率が残る。(1106) の後の頻度への移行で (1112) を得る。$\square$

## 188.2　情報量への帰結

特に $q=1$ とする。位置の集合 $\mathcal U\subset[-H/2,H/2]$ を任意に指定し $N=|\mathcal U|$ とする。$k_0\le k\le N,\ 1\le m\le(1/4-\tau)\log k$ なら、位置まで区別した異なる $m$ 点集合で、
* $\mathcal U$ に含まれ、ある $n$ で $\mathcal P(n)$ の最初の $m$ 点となり、
* そうなる $n$ がそれぞれ $X^{1-2\omega}$ 個以上ある

ものの個数は少なくとも
$$
 \frac{\binom Nm}{\binom km}\ge (N/k)^m .
 \tag{1113}
$$
実際、全ての $k$ 点集合が少なくとも一つを含む。各 $k$ 点集合で取り得る最初の $m$ 点は高々 $\binom km\le\exp(O(v^2))=X^{o(1)}$ 通りなので頻度も付く。あとは二重計数である。同じ位置集合への平行移動を同一視し $m-1$ 個の間隔列だけにしても $N$ で割る損失で足りる。各間隔列の異なる先頭の数を数えるには、対応する $m$ 点集合を一つ固定すればよい。

例えば $N\to\infty,\ k=\lfloor\sqrt N\rfloor,\ m=\lfloor(1/4-\tau)\log k\rfloor$ なら、間隔列の種類数は
$$
 \ge\exp\big\{(1/16-\tau/4-o(1))(\log N)^2\big\}.
$$
固定 $m$ で $k$ を大きな定数に取れば $\gg_m N^{m-1}$ 種類。$m=o(\log N)$ なら $k$ を $\max(k_0,\lceil\exp(m/(1/4-\tau))\rceil)$ として $N^{m-1}\exp(-O_\tau(m^2+m\log k_0))$ 種類以上である。$\mathcal U$ は区間でなくてもよい。

**読み方。** $X$ と法の情報だけで、同じ先頭に対する周囲の全パターンをあらかじめリストにするなら、(1113) の種類を落とせない。これは最悪時を漏らさずに列挙する場合の制約である。ランダムな先頭に対する Shannon エントロピー、または先頭 $n$ の全桁を読むアルゴリズムの計算量の下限は与えない。

## 188.3　先行研究との位置関係

* Maynard の [*Dense clusters of primes in subsets*](https://arxiv.org/abs/1405.2593v2), Theorem 3.1 は選ばれた許容線形形式という一般的な設定で対数個の素数を得る。ここでは平行移動に絞り、許容性の前処理、$1/4$ に近づく係数、増大する候補数、外部位置の同時抑制を一つの範囲で扱った。係数 $1/4$ 自体は分布水準 $1/2$ と Maynard 型の二乗の自然な尺度に対応する。
* 大きな外側の空白の尺度は [OpenAI, Improved Long Gaps Between Primes](https://github.com/openai/LongGapsBetweenPrimes) と同じ。全体を空にする場合から、内部の任意集合に多数の素数を置く場合へ目的を変えた。ここでの導出は第168・181〜184・186・187章で追える。第167・169〜171章の精密な二点係数や切替の議論は使わない。
* この射程の全てを同時に含む既発表結果は確認できていない。著者による本稿内の検算であり、専門家の独立査読や形式証明は受けていない。巨大な閾値の一様性と剰余の世界から実際の素数への移行が特に検査を要する箇所である。
