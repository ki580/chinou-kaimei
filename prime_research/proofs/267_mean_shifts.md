# 267　ずれの二乗和を小さくする

第264章では個別の振幅を主項で置き換えた。しかし過去の長さが $H$ のときは周波数の幅 $1/H$ の中で平均できる。そのための別の評価を導く。第219章からの変化は、ずれに掛ける数列の二乗和を 1 としてよいこと、そして零点を必要としないことである。

**補題267.** $g,\theta,E_r$ は第262章の通り。$0<\epsilon<1/100$ を固定し
$$
 1\le H\le X^{4/5-\epsilon},\qquad
 X^\epsilon\sqrt H\le R\le X^{1/2-\epsilon}.
 \tag{1440}
$$
任意の複素数列 $|b_r|\le1$ について
$$
 \begin{split}
 A(k)&=\sum_{r\asymp R}^{\flat}\frac{b_r}{\varphi(r)}
     \sum_{a\bmod r}^* e(ak/r)\ E_r(a;g)/X,\\
 &\boxed{\ \sum_{|k|\le H}|A(k)|^2\ll_{g,\epsilon} X^{-c_\epsilon}\ },
 \qquad c_\epsilon>0 .
 \end{split}\tag{1441}
$$
有限階の導関数の上界について一様に使える。$A(0)=0$ は厳密である。特に $b_r=\mu(r)$ のとき主項と誤差の積の Fourier 係数を二乗和で抑えたことになる。

## 267.1　小さい導手

$\sum_{0<|k|\le H}|u_k|^2=1$ として $\sum u_k A(k)$ を抑える。第219章 (1256b) の計算を使う。定数指標は $E_r$ の引き算で消えている。$t>1,\ r=ts,\ d\mid s,\ k=\pm dj$ で、$t\asymp T,\ s\asymp S,\ d\asymp D,\ TS\asymp R$ の二進区間に分ける。端の 1 と符号は別々でよい。
$$
 \begin{split}
 \Gamma_\chi&=X^{-1}\sum_y\theta(y)g(y/X)\chi(y),\\
 C_d(\chi)&=\sum_{j\le H/d}u_{\pm dj}\overline{\chi(j)},\qquad
 v_d^2=\sum_{j\le H/d}|u_{\pm dj}|^2 .
 \end{split}
$$
固定した $s,d$ に対し、絶対値を取った上界は (1256c) より
$$
 X^{o(1)}\frac{d}{s^2}\cdot
 \frac1T\sum_{t\asymp T}\sum_{\chi\bmod t}^*
     |\Gamma_\chi C_d(\chi)|.
 \tag{1442}
$$
星は原始指標である。平方因子の条件などは和の範囲を広げて落とせる。

通常の乗法的大篩で $\sum_{t,\chi}^*|\Gamma_\chi|^2\ll L$、$\sum^*|C_d|^2\ll(T^2+H/d)v_d^2$。一方
$$
 \sum_{d\asymp D}\sum_{\substack{s\asymp S\\d\mid s}}\frac d{s^2}v_d
 \ll S^{-1}\sum_{d\asymp D}v_d
 \ll X^{o(1)}\sqrt D/S .
$$
最後は Cauchy–Schwarz と $\sum_d v_d^2\le\max_{1\le k\le H}\tau(k)$ による。従って (1442) の総和はこのブロックで
$$
 \ll X^{o(1)}\left(S^{-1/2}+\sqrt H/R\right).
 \tag{1443}
$$
$S\ge X^{\epsilon/10}$ はこれで終わる。以下 $S<X^{\epsilon/10}$ なので $T^2\ge H X^{3\epsilon/2}$、$T\le 2X^{1/2-\epsilon}$。$\theta$ を $\Lambda$ に変える誤差は一指標あたり $O(X^{-1/2}L^2)$、全指標の二乗和の平方根でも $O(T X^{-1/2}L^2)$ なので十分である。

## 267.2　小さな因子が一つあるとき

$\lambda=\epsilon/100$、整数 $J>10/\lambda$ を固定する。第200.3節と同じ Heath-Brown の恒等式を $J$ で使う。すなわち $\mu_0=\mu 1_{[1,(C_g X)^{1/J}]}$ とし、$g$ の台の上端を $C_g$ 以下とする。$y\le C_g X$ で
$$
 \Lambda=\sum_{i=1}^J(-1)^{i-1}\binom Ji
       \mu_0^{*i}*1^{*(i-1)}*\log.
$$
各因子に滑らかな二進分割を使う。$\mu_0$ の切断はそのままでよい。長さの積は $\asymp_J X$。$g$ は $\Re s=0$ の Mellin 反転で切り離す。虚部は $X^{\lambda/100}$ 以下としてよく、尾は任意の冪節約にできる。積の係数はすべて $X^{o(1)}$ 以下。二進区間の選択も $X^{o(1)}$ 通りである。

積の中でいくつかの長さの積 $N$ が
$$
 X^\lambda\le N\le X^{1/5+2\lambda}
 \tag{1444}
$$
に入れば、それと残り $M\asymp_J X/N$ に分ける。$|C_d|$ は共役して $N$ 側に掛けてよい。掛けた係数の二乗和は約数関数による Cauchy–Schwarz で $X^{o(1)}N v_d^2$。$K=H/d$ として大篩を二回使い、(1442) の $d/s^2$ の後に
$$
 \ll \frac{X^{o(1)}v_d}{T\sqrt X}
           \sqrt{(T^2+M)(T^2+N K)} .
 \tag{1445}
$$
平方根を展開すると $v_d X^{o(1)}$ に掛かる四項は
$$
 T/\sqrt X,\quad \sqrt{M/X},\quad
 \sqrt{NK/X},\quad O_J(\sqrt K/T).
$$
すべて固定の冪だけ小さい。$s,d$ の和は (1443) の前の式で処理できる。

## 267.3　小さい因子のない場合

(1444) が不可能なら、長さ $<X^\lambda$ の因子は全部掛けても $X^\lambda$ 未満である。途中で初めて越えた積が (1444) に入るためである。$\mu_0$ の全因子はこの中に入る。残りは長さ $>X^{1/5+2\lambda}$ なので高々四つ、全部が滑らかな $1$ か $\log$ の因子である。最大の長さ $N_0$ は
$$
 N_0\gg_J X^{(1-\lambda)/4}\gg \sqrt T\,X^{\epsilon/3}.
$$
この因子だけ原始指標の Poisson 公式で変換する。第219.4節と同じく、前の定数は絶対値 $\ll N_0/\sqrt T$、新しい長さは $N_1=X^{\lambda}T/N_0$ 以内、零周波数はない。尾は Mellin 虚部の上限と部分積分により任意の冪節約となる。$N_1<1$ ならこれで終わる。

変換された和だけを共役しても絶対値は変わらない。導手に依存する重みは $t/T$ の Fourier 展開で分離する。詳しくは $w$ を元の因子の重みとし、$|\ell|\le N_1$ で $\widehat w(\ell N_0/(Tv))$ を $1\le v\le2$ で使う。$v$ の二階までの導関数の上限は $O(X^{2\lambda}L)$、従って展開係数の絶対和もこの範囲で足りる。残りの全因子と合わせた長さは $P\ll_J X^{1+\lambda}T/N_0^2$ である。乗法的大篩によりこの部分の $\Gamma_\chi$ の二乗和は
$$
 \ll X^{4\lambda+o(1)}
        \frac{N_0^2}{T X^2}(T^2+P)P
 \ll X^{5\lambda+o(1)}\left(T^2/X+X^\lambda T/N_0^2\right).
 \tag{1446}
$$
右辺は負の固定冪。$C_d$ の大篩と合わせて (1442) を抑えられる。これですべての場合が尽き、双対性から (1441) を得る。$\square$

$4/5$ は、五つの変数がすべて $X^{1/5}$ 近辺にいる場合に由来する。四つなら上の Poisson 変換で短くできる。五つで同じことをするには $T<X^{2/5}$ が必要になる。
