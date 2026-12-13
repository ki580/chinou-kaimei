# 347　別の座標の目盛りを重ねたとき

$S_x=\{1\le s\le H:x-s\ \mathrm{prime}\}$ とする。第346章の範囲で
$$
 B=\frac{\log Q}{v}=\frac{\log H}{16v},\qquad 2\le B .
$$
絶対座標 $x$ を知らない観測者が、真の素数までの距離 $s$ に対して、別の整数 $y$ を原点だと想像する。$y-s$ を小さい素数で試し割りする前の段階で次が成り立つ。

**定理347。** $O(XL^{-100})$ 個を除く $x\in[X/3,3X]$ について、全ての整数 $y\ne x,\ |y-x|\le 3X$ に同時に
$$
 \boxed{\displaystyle
 \#\{s\in S_x:\ p\nmid y-s\ \text{for every prime }L<p\le Q\}
        \le C_0\,\frac{H}{LB}.}
 \tag{1713}
$$
有効な $p$ を $p\nmid y-x$ に限ってもよい。従って $[X,2X)$ 内の真の素数列の二つの平行移動の重なりにも使える。**比較相手 $y$ は例外集合の中でもよい**。$y$ 全体に確率の和を取らない。

## 証明

$h=y-x,\ \mathcal P=\{L<p\le Q:p\nmid h\}$ とする。$p\in\mathcal P$ ごとに
$$
 f_p(s)=1_{s\equiv y\bmod p}-\frac{1_{s\not\equiv x\bmod p}}{p-1},
 \quad g_p=-\frac p{p-2} f_p,\quad a_p=\frac p{(p-1)(p-2)}.
$$
$f_p$ は第346章の局所空間に属し、二乗平均は $(p-2)/(p(p-1))$。$g_p$ の二乗平均と、二つの余りを共に外した位置での値が、どちらも $a_p$ になる。$\mathcal D$ を $\mathcal P$ から作る $d\le Q$ の平方因子なしの数全体（1 を含む）とし、
$$
 F=\sum_{d\in\mathcal D}\prod_{p\mid d}g_p,\qquad
 G=\sum_{d\in\mathcal D}\prod_{p\mid d}a_p .
$$
対象点で $F=G$、一方 $d/\varphi(d)\le\exp(O(\log Q/(L\log L)))\le2$。従って定理346の右辺は $\le 2 C H G/L$ である。

$G\gg B$ を確かめる。$B$ が有界なら $G\ge1$ でよい。他では $\mathcal P$ 中の $p\le Q^{1/10}$ だけを使う。$\sum_{p>L,p\mid h}1/p\le\log(3X)/(L\log L)$ より、Mertens の積を用いると $\prod(1+a_p)\asymp B$。この積を展開した項を重みで正規化すると
$$
 \mathbb E\log d=\sum\frac{a_p\log p}{1+a_p}
 \le \tfrac1{10}\log Q+O(1).
$$
よって $d\le Q$ だけで半分以上が残る。これで (1713) を得る。

## 別の見方と限界

第346章は素数を単に「候補のうちの密度 $1/L$」と置く近似を使わない。原点が違うと、真の素数を生むために既に空いていた余りと、新たに空でなければならない余りとが別々になる。区間内で積に使える分母を $Q$ までに限ると、余分に払う因子が $1/B$ になる。$H$ が $X$ の固定小べきなら $v/L$ の因子は古典的な素数対上側篩でも定数倍まで得られる。$H$ が対数のべきのとき、全ての $x$ を扱う通常の上側篩の $H/(\log H)^2$ 程度とは大きさが異なる。

これは**重なった数を減らす**定理で、$|S_x|$ 自体には下界を与えない。$|S_x|\le C_0 H/(LB)$ のとき、別の原点の排除に足りない。$B$ を固定したままこの障害が消えるとは主張しない。
