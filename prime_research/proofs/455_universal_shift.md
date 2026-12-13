# 455　独立箱の坂の傾きと、二つの解読時期に共通する定数

$$
 A(u)=\mathbb E_Z[Z e^u e^{-Z e^u}].
$$
これは指数分布 $E$（平均 1）を $Z$ と独立に選んだときの $\log E-\log Z$ の密度。従って
$$
 \int_{\mathbb R} A(u)du=1,\quad
 \int_{\mathbb R} u A(u)du=-\gamma-\mathbb E\log Z.
 \tag{2055}
$$
$A$ とその固定階導関数は $O(g(e^u))$。第451章の $g$ である。(2052) と $Q$ 箱の積の近似から $L/2\le q\le 2L$ に一様に
$$
 Q[B_q(m+1)-B_q(m)]= A(\log Q-m/Q)+O(L^{-.45}).
 \tag{2056}
$$
実際、$y=z\lambda$ として $y(1-y/Q)^{Q-1}=y e^{-y}+O(1/Q)$ が $0\le y\le Q/2$ で一様である。

$D_q$ と $D=m(\log m+C)/(2L)$ の差は $m\log(L/q)/(2L)$。$u=\log Q-m/Q$ が有界ならこの差は $O(1)$。全体でも $O(v)$。第454章と同じ長さ 1 ごとの足し合わせで、(2056) の一階差分を掛けた差の寄与は $o(1)$。これで (2031) 第一行が示された。

さらに素数定理の誤差項 $O(L\exp(-c_1\sqrt{\log L}))$ と部分積分により、任意の固定 $J$ に対し
$$
 \begin{split}
 B(m+1)-B(m)
 &=\int_{L/2-1}^{2L-1}
        A(\log y-m/y)\frac{dy}{y}+O_J(v^{-J})\\
 &=\int_{-\infty}^\infty \frac{A(u)}{1+w(u)}du+O_J(v^{-J}),\\
 &\hspace{20mm}w(u)+\log w(u)=\log m-u,\qquad w(u)>0 .
 \end{split} \tag{2057}
$$
$y$ は連続化した $q-1$。被積分関数の変動は $O(1/L)$、打ち切った外側では $A$ が指数減衰する。$|u|\le v/3$ なら
$$
 w(u)=v-u+O((1+|u|)/v),\qquad
 \frac{1}{1+w(u)}=\frac1v+\frac{u-1}{v^2}+O((1+|u|)^2/v^3).
$$
(2055) を代入すれば
$$
 B(m+1)-B(m)=\frac1v+\frac{-\gamma-\mathbb E\log Z-1}{v^2}+O(v^{-3}).
 \tag{2058}
$$
$D=\tfrac12(v+c)(v+\log v+C+O(1/v))$ を掛けて (2031) 第二行。$c=\gamma+o(1),\ \gamma-1+o(1)$ と $\mathbb E\log Z=0,-1$ が対応し、(2032) が従う。定理案449の証明を終える。$\square$

一般の $Z$ に対しても $B(m)$ が $L$ を横切るときは $c=\gamma+\mathbb E\log Z+o(1)$。このため (2032) は二得点に限られない。実際 (2049) の条件付けから
$$
 B_q(m)=\Pr(\log E-\log Z>u)+O(L^{-.45})
$$
が中央の法で成り立つ。これから $1_{\{q\le L\}}$ を引いて $\log q$ を掛けて足す。$u$ への変換で $dq/du=(1+o(1))L/v$ が各固定有界範囲で成り立ち、差の外側は指数減衰する。$q=L$ で $u=-c+o(1)$。従って
$$
 B(m)-L=\frac Lv(c-\gamma-\mathbb E\log Z+o(1)).
$$
$B$ は単調であり、前後で $c$ を固定量だけ動かせば中心の主張を得る。ここでの共通性は独立箱の**平均**の交点で測ったときのもの。有限の各入力の交点を求めるには漸近式の代わりに (2029) の漸化式を使える。
