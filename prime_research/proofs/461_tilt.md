# 461　二乗平均の中で小素因数の重みを保つ

第460章の (2079) を証明する。分母の最大公約数を消す手順は Uğurdoğan Lemma 5.1 のものである。ここでは $\rho$ に置き換えたときの**平均の減少を残す**必要がある。

## 461.1　周期平均

二乗を展開し、二つの約数を $r_1=ba,\ r_2=bc,\ (a,c)=1$ とする。$b,a,c$ は互いに素で平方因子を持たない。$m=bac\le R_*^2,\ n=mt,\ (m,t)=1$。乗法性で重みは $\rho(m)\rho(t)$。$n\in I_{r_1}\cap I_{r_2}$ は $t$ に一つの区間 $(A,B]\subset(N/m,2N/m]$ を課す。空なら零。二位相の差は
$$
 \mathrm e_{ba}(-\nu M\overline{P_0ct})
 \mathrm e_{bc}(\nu M\overline{P_0at})
 =\mathrm e_{ac}(K\bar t),\qquad (K,ac)=(\nu,ac).
 \tag{2081}
$$
実際、分母を $m$ にすると分子は $b$ を法として零、$a,c$ でそれぞれ $-\nu M\overline{P_0t},\ \nu M\overline{P_0t}$。$P_0,M$ は $m$ で単元。$ac=1$ なら値は 1。非単元で零とした周期関数の平均は
$$
 \alpha=\frac{\varphi(b)}m c_{ac}(K),\qquad
 |\alpha|\le\frac{(\nu,ac)}{ac}.
 \tag{2082}
$$
$c_j(K)$ は Ramanujan 和。各素数での値は $p\mid K$ の場合 $p-1$、他は $-1$ である。

## 461.2　平均の大きさ

$\rho=v_w*\ell_{-1}$ とする。$v_w$ は (2064) の準備の $\lambda$ を $\rho$ に置いたもの。同様に
$$
 \sum_i |v_w(i)| i^{1/y}\ll y^{O(1)} l^{O(1)},\quad
 0<\sum_{(i,m)=1} v_w(i)
 =\prod_{p\nmid m}(1-1/p)(1+\rho(p))
 \ll y^{w-1}l^{O(1)}.
 \tag{2083}
$$
第一の評価では $p\le Y$ の $O(1/p)$ の項に $p^{1/y}\le e$ を使い、$p>Y$ では (2064) の証明と同じ。第二は符号を保つ。$p\le Y,\ p\ge5$ で局所因子は高々 $1+(w-1)/p+O(1/p^2)$、$p>Y$ は高々 $1+O(1/p^2)$。$m$ を割る素数の省略による増加は高々 $\prod_{p\mid m}(1-1/p)^{-1}\ll\log\log(6m)\ll l$ である。

$t=ij$ と展開し $i$ が単元なら $j$ に関する周期平均も $\alpha$ である。完全周期を引いた区間和は $O(m)$。$i\le \exp(T/4)$ で $1/j$ を部分和分すれば、区間ごとの和は
$\alpha\log(B/A)+O(m^2 i/N)$。
より大きな $i$ は元の調和和も積分も $O(1)$。$m\le R_*^2=\exp(o(T)),\ N\ge e^T/2$ なので (2083) の絶対値の方で、打切りと周期の両誤差を $O_J(T^{-J})$ にできる。実際裾には $\exp(-T/(4y))$ が掛かり、$T\ge l^{10}$。従って
$$
 \sum_{\substack{A<t\le B\\(t,m)=1}}\rho(t)\mathrm e_{ac}(K\bar t)
 =\alpha\log(B/A)\sum_{(i,m)=1}v_w(i)+O_J(T^{-J})
 \ll l^{O(1)}y^{w-1}\frac{(\nu,ac)}{ac}+O_J(T^{-J}).
 \tag{2084}
$$

## 461.3　対角の費用

$\sum_{p\mid b\Rightarrow p\le Y}\rho(b)\ll y^w$。$a,c$ にも同じ上界があるため誤差は十分大きい $J$ で吸収できる。主項では $(a,c)=1$ から $(\nu,ac)=(\nu,a)(\nu,c)$ であり
$$
 \sum_a\rho(a)\frac{(\nu,a)}a\ll\log(2\nu).
$$
これは $p\nmid\nu$ で積が絶対収束し、他では $1+\lambda(p)$ 以下であることから従う。(2084) に $\rho(m)$ を掛けて足せば $y^{w-1}y^w$ と $\log^2(2\nu)$ を得る。これで (2079) が示され、(2080) と第458、459章から (2066)、従って (2063) が従う。$\square$
