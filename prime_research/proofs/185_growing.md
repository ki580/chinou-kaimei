# 185　倍率と個数を同時に増やせる範囲

## 185.1　一つの数値境界

$L=\log X,\ v=\log L$。$0<\tau<1/10$ を固定する。$0<h\le L$ は実数、$q$ は正整数、$a$ は既約類、$m\ge0$ は整数、$\lambda\ge0$ とする。次の範囲を取る。
$$
 \log(h/q)\ge\tau v,\qquad
 \frac{m}{\log(h/q)}+\frac{\lambda}{v}\le\frac14-\tau .
 \tag{1101}
$$
特に $h=L,\ q=1$ なら $m+\lambda\le(1/4-\tau)\log_2 X$。このとき十分大きい全ての $X$ について、次を満たす異なる $p_i\in[X,3X]$ が存在する。
$$
 \begin{gathered}
 p_i,\ldots,p_{i+m}\equiv a\bmod q,\qquad
 p_{i+m}-p_i\le h/3,\qquad
 p_{i+m+1}-p_i>\lambda L,\\
 p_{i+j}-p_{i+j-1}\ge c_\tau h/(m+1)^2\qquad (1\le j\le m).
 \end{gathered}\tag{1102}
$$
$h\le\lambda L$ なら全ての長さ $y\in[h,\lambda L]$ について $(p_i,p_i+y]$ に**ちょうど $m$ 個**入る。整数 $n$ からの $(n,n+y]$ についても同じ $m$ と剰余を得る。この条件下での出発素数、出発整数の数は共に
$$
 \boxed{\quad X\exp(-L^{1-\tau})\quad}
 \tag{1103}
$$
以上。(1102) だけなら $h\le\lambda L$ を課さずに (1103) が成立。比率が 0 に向かう下界であるが、例えば $X^{0.9999}$ より最終的に大きい。

**証明。** $U=(1+\xi)(m+1)$、$0<\xi<\tau/10$。区間 $[1,h/3]$ を $2r$ 等分し奇数番目にある $a\bmod q$ の位置をそれぞれ一箱にする。$r=\lceil C'_\tau(m+1)^2\rceil$ は後から定数を選ぶ。各箱の目標は $U/r$。$[1,(\lambda+2)L]$ で他の全既約位置を一箱とし目標は 0。非既約位置には $q\mid n$ の下で素数はない。奇数番目の各箱は $N\asymp_\tau h/(rq)$、最後の箱は $\gg L\varphi(q)/q$ の大きさ。補集合の公差 $q$ の各数列は区画ごとに切っても (1085) の前の長さ条件を満たす。$C=10$ とし、各箱で $T=(1-2\tau)\min(\log N,v)$。全箱について $d$ の和は $\lambda+2+o(1)$、奇数番目の分は $O(1)$。従って (1085) 左辺は高々
$$
 \frac{(1+\xi)m/\log(h/q)+\lambda/v+o(1)}{1-2\tau}
 <1/4-\tau/4 .
$$
$\epsilon>0$ を $\min(\xi/10,\tau/8)$ より小さく取れる。

奇数番目の総素数数を $S$ とする。(1086) から $\mathbb E_W S\ge(1-\epsilon)U-v^{-10}$、$\mathbb E_W S^2\ll_\tau U^2$。従って
$$
 \mathbb P_W(S\ge m+1)\ge
 (\mathbb E_W S-m)^2/\mathbb E_W S^2\gg_\tau1 .
$$
外に余分な素数がある確率は $v^{-10}$ 以下、一箱に複数入る確率の和は $\le(C_\epsilon U^2/r+v^{-10})/2$。従って $C'_\tau$ を十分大きく決めて事象を同時に起こせる。重みを外すと少なくとも $X\exp(-O_\tau(v\log v\,L^{1-2\tau}))$ 個。最後の $m+1$ 個の先頭を取って (1102) を得る。出発点をその直後の短い区間にずらしてもよい。一つの先頭に結びつく元の $n$ は $O(L)$ 個で、この損失も (1103) に収まる。$\square$

## 185.2　両側の空白と個数のずれ

$(\lambda_-+\lambda_+)/v\le 1/4-\tau,\ \lambda_\pm\ge0$ なら、(1103) 個以上の素数が左右にそれぞれ長さ $\lambda_\pm L$ の空白を持つ。実際、長さ $L$ の中央の一箱に目標 $u>0$、その左右の長さ $\lambda_\pm L$ に目標ゼロを設定する。$q=1$ とし、極端に短い側は $L$ に延ばす。$u$ を小さく固定すると
$$
 \mathbb P_W(S_{\rm 中央}=1)\ge
 \mathbb E_W S_{\rm 中央}-\mathbb E_W[S_{\rm 中央}(S_{\rm 中央}-1)]
 \ge (1-\epsilon)u-C_\epsilon u^2-o(1)>0 .
$$
(1085) には $O(1/v)$ の追加で足りる。元の $n$ の重複度は $O(L)$。

別の読み方もある。任意の固定 $d>0$ と $0<\sigma<1/2$ に対し、長さ $d L v$ の区間で個数が
$$
 (\sqrt d+\sigma)^2 v\ \text{以上}
 \qquad\text{または}\qquad
 (\max(0,\sqrt d-\sigma))^2v\ \text{以下}
 \tag{1104}
$$
となる出発整数は、上下**それぞれ** $X\exp(-L^{1-\eta})$ 個以上ある。$\eta=\eta(d,\sigma)>0$。実際、各場合に $\sigma$ を少し大きくした目標を一箱に与え、(1085) で $T=(1-\delta)v$、$\epsilon,\delta$ を十分小さく取る。上側は一次と二次、正の下側は Markov、ゼロは目標ゼロによる。ここでの尺度では (1104) の境界が極値だとは考えない。

## 185.3　比較

[Maynard, Dense clusters of primes in subsets](https://arxiv.org/abs/1405.2593v2), Theorems 3.2, 3.3 には、長さ $y$ に $\gg\log y$ 個の素数を持つ多数の区間と、$m\le c_\epsilon\log_2 X$ の短い同剰余列がある。ここでは個数、圧縮した幅、法、その後の空白を一緒に動かす (1101) を与えた。特に $h=L^\alpha,\ q=L^{\beta+o(1)}$ なら、$m/v$ の許容上限を $(\alpha-\beta)(1/4-\lambda/v)$ の内側まで明記できる。既存の頻度下界の方が良い範囲もある。固定数の短区間での比較は第178章を参照。ここで扱ったのは大きな $X$ で同時に変動する量であり、小さい $m$ での $H_m=\liminf(p_{i+m}-p_i)$ の記録更新を意図しない。
