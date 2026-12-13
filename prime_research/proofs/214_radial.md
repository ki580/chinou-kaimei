# 214　平方根より長い剰余の和を同じ位置で二度観測する

短い窓の素数個数は、どれほど正確に平均にそろえることができるか。正負を混ぜて隣の窓を差し引く場合も調べる。以下では $X$ を大きくし $L=\log X$、$\theta(n)=1_{\mathbb P}(n)\log n$、$\Lambda$ は von Mangoldt 関数とする。

## 214.1　観測量

平方因子を持たない $r$ に対して
$$
 R_r(n)=\prod_{p\mid r}(1-p1_{p\mid n}),\qquad
 B_m(n)=\sum_{r\le Z}^{\flat}\frac{m(r)}{\varphi(r)}R_r(n)
       =\sum_{d\mid n}\rho_m(d).
 \tag{1232}
$$
$\flat$ は平方因子を持たない整数への制限を表す。$Z\le X^{0.509}$。$R_1=1$。全ての素数 $p\le Z$ について $n\bmod p$ を独立一様に選ぶ仮想平均を $\mathbb E_0$ とする。$R_p$ は平均 0、二乗平均 $p-1$。CRT（中国剰余定理）により
$$
 \mathbb E_0 B_m B_{m'}=\sum_{r\le Z}^{\flat}m(r)m'(r)/\varphi(r).
 \tag{1233}
$$
実際の整数に対しても、**ある約数を含む周波数だけ**を取り出して (1233) を使える。$\tau$ は約数個数。記号 $m$ による周波数の選択に素数判定の結果は使わない。

**補題214.** $C$ を固定し $|m'(r)|\le\tau(r)^C$ とする。$m$ は
$$
 m(r)=1_{r\le z}\sum_{\substack{a\mid r\\a\le X^{0.48}}}\lambda(a),
 \qquad |\lambda(a)|\le\tau(a)^C,\quad z\le Z
 \tag{1234}
$$
またはその有界個の和。$I\subset[X/2,3X]$ は任意の区間。このとき任意の固定 $A$ で
$$
 \sum_{n\in I} B_m(n) B_{m'}(n)
 = |I|\mathbb E_0 B_m B_{m'}+O_{A,C}(X L^{-A}).
 \tag{1235}
$$
$|I|$ は実長。$\lambda$ は複素数でもよい。ここで必要な長さの条件は実は $0.48+0.509<1$ に当たるものだけである。

## 214.2　Möbius 関数の和

$D$ は固定とする。$X^\eta\le u\le X$、$\eta>0$ 固定、$v\le X^D$ のとき、一様に
$$
 \sum_{\substack{b\le u\\(b,v)=1}}\mu(b)\frac b{\varphi(b)}
 \ll_{\eta,D,A} u L^{-A}.
 \tag{1236}
$$
実際、左辺の係数の Dirichlet 級数を $\zeta(s)^{-1}C_v(s)$ と書く。$p\mid v$ の $C_v$ の因子は $(1-p^{-s})^{-1}$、他は
$1-\sum_{j\ge1}p^{-js}/(p-1)$。$\Re s=1-1/\log L$ で $C_v$ の絶対係数和は $L^{O_D(1)}$ 以内。$p\mid v,\ p\le L^2$ では逆数和を使い、$p>L^2$ では個数 $O_D(L)$ を使えばよい。従って畳み込みで $C_v$ 側の変数が $\sqrt u$ を超える部分には $u^{-1/(2\log L)}$ の節約があり、残りには古典的な素数定理の形 $\sum_{n\le y}\mu(n)\ll_B y(\log y)^{-B}$ が使える。

## 214.3　対角の床関数の誤差

平方因子を持たない $d$ について
$$
 \rho_m(d)=\mu(d)\frac d{\varphi(d)}
     \sum_{\substack{k\le Z/d\\(k,d)=1}}^\flat\frac{m(dk)}{\varphi(k)} .
 \tag{1237}
$$
それ以外は 0。特に $|\rho_{m'}(e)|\ll_C L^{O_C(1)}\tau(e)^C$。ここでは必要に応じて $\sum_{a\le X}\tau(a)^D/a\ll_D L^{O_D(1)}$ と $a/\varphi(a)\ll L$ を使う。前者は Euler 積で直ちに従う。

$e\le Z$ を固定し $e\mid n$ とする。$m$ について (1234) の一項 $a\mid r$ を固定する。$a$ は平方因子を持たない場合だけでよい。$d=g h b$ と書く。ただし
$$
 g=(d,e),\qquad h=(d/g,a),\qquad (b,ae)=1 .
$$
$g\mid e,\ h\mid a,\ (e,h)=1$。$[d,e]=e h b$。$a\mid dk$ の条件は $\alpha=a/(a,gh)$ が $k$ を割ることに等しく、$b$ によらない。$K=X/(eh)\ge X^{0.011}$ と置く。$b$ ごとの計数誤差は
$$
 \mathcal R(b)= \#\{n\in I:e h b\mid n\}-\frac{|I|}{e h b}.
$$
$|\mathcal R(b)|\le2$。$b\le K L^{-D_1}$ の場合はこれをそのまま使う。それより大きな $b$ を二進区間 $b\asymp U$ に分けると、$\mathcal R$ の上限と全変動の和は $O(K/U)$ である。$U\gg K$ では床関数が両方ゼロになる点も使った。$g,h,k$ を固定すれば (1237) のうち $b$ の因子は
$$
 \mu(b)b/\varphi(b),\quad (b,aek)=1,\qquad b\le z/(g h k).
$$
(1236) と部分和分で、大きな $b$ の各区間はこの因子と誤差を掛けて足すと $O_{D_1}(K L^{-D_1})$。$U\gg X^{0.01}$ だから任意の固定 $D_1$ を許す。残りの係数の和には
$$
 \frac{g h}{\varphi(g h)}
 \sum_{\alpha\mid k,\ k\le Z}\frac{1}{\varphi(k)}\ll L^{O(1)}/\alpha
$$
を使う。$\alpha h=a/(a,g)$ であるから、$a,e$ を固定して $g,h$ も足した総誤差は、$\lambda(a),\rho_{m'}(e)$ を除いて
$$
 \ll X L^{O(1)-D_1}\tau(e)\tau(a)\frac{(a,e)}{ae}.
$$
最後に $\sum_{e,a\le X}\tau(e)^D\tau(a)^D(a,e)/(ae)\ll_D L^{O_D(1)}$ は共通約数に分解して得られる。$D_1$ を十分大きくすれば (1235) の誤差になり、置換後の主項は正確に (1233) となる。$\square$

普通に各対の誤差を 1 とすると必要な条件は $Z^2=o(X)$ だった。ここでは $a$ を固定した後の自由な因子 $b$ に符号がある。この自由度を残せば $Z^2>X$ の場合も扱える。$m,m'$ が共に全く任意の場合まで示したわけではない。
