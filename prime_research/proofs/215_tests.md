# 215　どの形の窓でも通用する分散の下界

## 215.1　必要な仮定を分離する

$\varepsilon_0=10^{-9},\ \sigma=20\varepsilon_0,\ S=X^\sigma,\ Z\le X^{0.509}$ とする。$m$ は実数で第214章の (1234) の形またはその有界個の線形結合、係数有界とする。以下の二条件を課す。

* $m(r)\ne0$ なら $r\ge X^{4\sigma}$。
* そうした $r$ の約数 $d$ 全体を $\mathcal D$ とする。任意の整数 $k$ で $1\le|k|\le X^{\varepsilon_0}$、$g$ を $[1/2,3]$ に台を持つ滑らかな固定関数とするとき、第200章で定義した $H$ について
$$
 \sum_{\substack{d\in\mathcal D\\(d,k)=1}}
 \left|\sum_y\theta(y)g(y/X)H_{d,-k,S}(y)\right|
 \ll_g X^{1-\sigma/2}.
 \tag{1238}
$$
ここで $-k$ は $d$ を法として読む。$g$ の固定とは任意の有限階の導関数が一様有界な族を含むものとする。

**定理215.** $m$ が上を満たすとき
$$
 J_X=\frac1L\sum_{r\le Z}^{\flat}\frac{2m(r)-m(r)^2}{\varphi(r)}.
 \tag{1239}
$$
$J_X\ge0$ とする。$1\le H\le X^{\varepsilon_0}$、任意の複素数列 $(c_s)_{1\le s\le H}$ について一様に
$$
 \boxed{\quad
 \frac1X\sum_{X<n\le2X}
 \left|\sum_{s\le H} c_s(\theta(n+s)-1)\right|^2
 \ \ge\ (J_X-o(1)) L\sum_{s\le H}|c_s|^2 .
 \quad}\tag{1240}
$$
ここで $\theta$ を $\Lambda$ に変えても同じ。$\theta(n+s)-1$ を $1_{\mathbb P}(n+s)-1/\log(n+s)$ に変えると右辺の $L$ を $1/L$ に変えたものが成立する。重複のない任意の形の窓を含む。

## 215.2　異なる二位置での観測

まず $B=B_m$。$B$ の各約数係数は $X^{o(1)}$、$B(n)$ も $n\asymp X$ で $X^{o(1)}$ である。$k\ne0$ の範囲を (1238) と同じとする。A. Walker, [Correlations of sieve weights and distributions of zeros](https://arxiv.org/abs/2101.04418v2), Proposition 2.1 によると、二つの $B$ のずらした積を、両方の引数が $(0,Y]$ に入る範囲で足せば、仮想平均に長さを掛けたものとの誤差は
$$
 \ll X^{47/74+o(1)} Z^{53/74}\quad(Y\asymp X).
 \tag{1241}
$$
$47+53\cdot0.509<74$。二つの上限の差と、端の $O(|k|+1)$ 項の補正で任意の部分区間に使える。Walker の $\rho_z^*$ は任意の有界な実係数に適用でき、誤差には上限の二乗が掛かる。中国剰余定理で主項は
$$
 \mathbb E_0 B(y)B(y+k)=\sum_{r\le Z}^{\flat}
 \frac{m(r)^2}{\varphi(r)^2}\prod_{p\mid r}(p1_{p\mid k}-1).
$$
絶対値は $X^{o(1)} |k| X^{-4\sigma}$ 以下である。$B$ 一つの平均は 0 に対し規格化前で $O(X^{0.509+o(1)})$ の誤差を持つ。部分和分で $g(y/X)$ を付けても同様。従って
$$
 \frac1X\left|\sum_y g(y/X) B(y)B(y+k)\right|
 \ll_g X^{-5\varepsilon_0}.
 \tag{1242}
$$

次は片方が素数の場合である。$y$ が台の中の素数なら $y>d$。$(d,k)>1$ なら $d\mid y+k$ は起きない。(1237),(1238) で $1_{d\mid y+k}$ を $(y,d)=1$ での小導手射影に置き換える。総誤差は $X^{1-\sigma/2+o(1)}$。各 $r$ で足し直すと、残るものは $y\bmod r$ の単元群上での $R_r(y+k)$ の導手 $\le S$ の乗法指標への直交射影である。$d\mid r$ の関数の射影を $r$ に引き上げる操作と、$r$ に引き上げた後の射影が可換だからである。

原始導手 $t\mid r$ の指標に対し、局所 Fourier 係数の絶対値は $p\mid t$ では $p/(p-1)$ 以下、$p\mid r/t$ では $p\mid k$ なら 1、そうでなければ $1/(p-1)$。これは $y\ne0\bmod p$ で値 1 が、$y=-k$ が単元ならそこだけ $1-p$ になることから分かる。よって係数の絶対値は $X^{o(1)} |k| t/r$ 以下。$t$ ごとの指標の個数は高々 $t$ で、$t$ の候補は $\tau(r)$ 個以下である。$m(r)/\varphi(r)$ を掛けた後で射影全部の大きさは
$$
 \ll X^{o(1)} |k| S^2\sum_{r\ge X^{4\sigma}}r^{-2}
 \ll X^{-2\sigma+\varepsilon_0+o(1)} .
$$
従って
$$
 \frac1X\left|\sum_y g(y/X) \theta(y)B(y+k)\right|
 \ll_g X^{-5\varepsilon_0}.
 \tag{1243}
$$
素数定理の誤差を $H$ 個分足す費用はここには出ない。

## 215.3　同じ位置と正の平方

$g\ge0$ とする。$Y_c(n)=\sum_s c_s(\theta(n+s)-1)$、$U_c(n)=\sum_s c_s B(n+s)$ と置く。$|Y_c|^2\ge2\Re(Y_c\overline{U_c})-|U_c|^2$ を $g(n/X)$ を掛けて足す。重みの引数を $(n+s)/X$ に変える費用は各対の平均で $O(X^{-1+\varepsilon_0+o(1)})$。異なる位置の項は (1242),(1243) と一つの $B$ の平均の評価を使い
$$
 O_g(X^{-5\varepsilon_0})\left(\sum_s|c_s|\right)^2
 =o(1)\sum_s|c_s|^2
$$
である。同じ位置では素数上の $B$ の値は $\sum^\flat m(r)/\varphi(r)$。古典的素数定理と (1235) の部分和分により
$$
 \frac1X\sum_n g(n/X)|Y_c(n)|^2
 \ge (L J_X\textstyle\int g-o(1))\sum_s|c_s|^2 .
 \tag{1244}
$$
$2m-m^2\le1$ と $\sum_{r\le Z}^{\flat}1/\varphi(r)=\log Z+O(1)$ より $J_X$ は有界。$[1,2]$ の指示を下から近似して (1240) を得る。最後に使った逆数和は $\sum^\flat r^{-s}/\varphi(r)$ から $\zeta(1+s)$ をくくり出すと、残りが $\Re s>-1/2$ で絶対収束し $s=0$ で 1 となることから従う。

素数冪への変更は $O(X^{1/2} L)$ 個の平行移動と Cauchy–Schwarz でよい。個数の形では試す関数を $U_c/L$ にする。(1243) の重みには $L/\log y$ を余分に掛けられ、同じ位置では $L/\log y=1+O(1/L)$。この変更で主項が $o(1)$ しか変わらないことは、(1239) の非負性から $\sum^\flat |m(r)|/\varphi(r)\ll L$ が平方完成と Cauchy–Schwarz で従うためである。$\square$

(1240) で平均を 1 の代わりに各位置の標本平均にしてもよい。実際 (1244) の証明で中心の項と $B$ の相関は定数倍しても小さい。$n/X$ の滑らかな関数で、固定した任意の階の導関数の上限が対数の固定冪以内のものも同様である。
