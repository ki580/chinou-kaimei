# 202　他の周期因子を消して逆数位相を残す

## 202.1　差分と完備化

$U,V$ は互いに素な正整数、$U$ は平方因子を持たず $X^{O(1)}$ 以下とする。$F$ は $V$ 周期で $|F|\le1$、$I$ は長さ $O(N)$ の区間とする。$1\le K\le N/V$ の整数に対し
$$
 \boxed{\quad
 \frac1N\left|\sum_{n\in I}F(n)1_{(n,U)=1}e_U(A\bar n)\right|
 \ll X^{o(1)}
 \left(\frac1K+
 \sqrt{(U,A)}\left(\frac1{\sqrt U}+\frac{\sqrt U}N\right)\right)^{1/2}.
 \quad}\tag{1188}
$$
$U=1$ も自明である。$A\bmod U$ は任意である。

区間の指示を掛けて区間外をゼロにし、和の変数を $jV,\ 1\le j\le K$ だけずらして平均する。$n$ の和は長さ $O(N+KV)=O(N)$ でよい。Cauchy–Schwarz の後、同じ $j$ 同士から規格化した平方の $O(1/K)$ が出る。残りは $F$ の外し方に注意する。$F(n+jV)=F(n)$ を使い、**平方を開く前に** $|F(n)|^2$ を 1 で上から押さえる。差が $iV,\ 1\le i<K$ の二項から、短くなった区間内で
$$
 1_{(n(n+iV),U)=1}\,e_U\big(A(\bar n-\overline{n+iV})\big)
$$
を足したものが残る。

法 $U$ で任意の加法周波数を掛けた完備和を考える。$p\mid U$ で $p\nmid Ai$ なら、法 $p$ の位相は二つの異なる単純極を持つ有理関数に一次式を加えたものである。Weil の有理関数の加法指標和の評価で $O(\sqrt p)$。単純極があるため $G^p-G+$ 定数の例外に入らない。$p\mid Ai$ では自明に $p$ 以下。中国剰余定理により全体は $X^{o(1)}\sqrt U\sqrt{(U,Ai)}$ 以下。区間を完備化すると $X^{o(1)}(1+N/U)$ 以下の倍率で済む。実際、区間の加法 Fourier 係数の絶対値和が $O(N/U+\log(2U))$ である。最後に
$$
 \frac1K\sum_{1\le i<K}\sqrt{(U,i)}
 \le\sum_{d\mid U}d^{-1/2}\le X^{o(1)}
$$
だから (1188) を得る。$\square$

## 202.2　法を動かすとき

$\Delta\ne0$、$|\Delta|\le X^{O(1)}$ ならば
$$
 \sum_{r\asymp R}(r,\Delta)^{1/2}\ll R X^{o(1)},\qquad
 \sum_{r\asymp R,\ s\asymp R'}(rs,\Delta)^{1/2}\ll RR' X^{o(1)} .
 \tag{1189}
$$
前者は $d\mid\Delta,\ d\mid r$ の和を取り $O(R/d)$ を使う。後者は $(rs,\Delta)\le(r,\Delta)(s,\Delta)$ から出る。四分の一乗でも同じである。選んだ $U$ が $r$ または $rs$ を割り、$A$ が $\Delta$ の単元倍であれば (1188) の最大公約数の損失はこの平均に吸収できる。ただし $\Delta$ を作ってから $r,s$ を動かせることが必要である。
