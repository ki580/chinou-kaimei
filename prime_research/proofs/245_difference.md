# 245　差から共通の法を消す

## 245.1　二つの合同

(1350) の、$p_1\ne p_2$ の二つの $\Delta$ から来る非零周波数を扱う。第234.3–4節で $d=r,\ r_i=p_i$ と取る。$n_i=g b_i,\ g\le X^\sigma$、$h_0$ は $g$ のうち $b_2$ と素因数を共有する素数冪の全ての積、$l=g/h_0$。$(g,re)=1$ なので
$$
 b_1-b_2=r e f,\qquad
 0<|f|\le F\ll N/(R E),\qquad 0<|h|\le H=X^\sigma R P^2/M.
$$
(1313) の相反の滑らかな因子は一項 $O(X^{-1+O(\sigma)})$ の誤差で 1 とする。全体でも規格化後 $\prec H X^{-1+O(\sigma)}$。$H<1$ なら残りは空である。

$g,h_0$、$p_i,h$ の法 $g$ での剰余を固定する。$p_1,p_2$ はもう一度別々の色に分ける。(1314) の後の二つの因子は $r,b_1,b_2$ の係数に入る。最初の因子は
$$
 e_{l b_1 p_2}(a h e f \overline{h_0 b_2 p_1})
$$
になる。$r$ による単元条件 $(r,p_1p_2)=1$ は最初の彩色で満たされている。重みは Li (27) の恒等式
$$
 \frac1r \widehat w(h M/(r p_1 p_2))
   =\int w(r t)e(-t hM/(p_1p_2))\,dt
$$
により、長さ $O(1/R)$ の積分で $r$ 側と $p_1,p_2,h$ 側に分かれる。

$(f,b_1,b_2)$ は $r$ を決定し、$f,r,b_1$ から $b_2$ が決まるので、全体で $\ll N^2/E$ 通り。ここで Cauchy–Schwarz を取る。その後、平方の内側にない制限を非負性で外す。$b_1\equiv b_2\bmod e,\ e\nmid b_1$ を残し、それぞれに滑らかな上界 $\Psi(g b_i/N)$ を入れる。残す単元条件は $(h_0 b_2 p_1,l b_1 p_2)=1$ である。これは $(h_0 b_2,l b_1)=1,\ (b_1,p_1)=(b_2,p_2)=1$ と、$p_i$ 側だけの条件からなる。$p_i>g$ であり、$h_0$ の定義に関わる追加条件も平方の外に置ける。従って
$$
 \mathcal Z=\sum_{0<|f|\le F}\sum_{b_1\equiv b_2\bmod e}^{*}
 \Psi(g b_1/N)\Psi(g b_2/N)
 \left|\sum_{\substack{p_1,p_2,h\\(h_0 b_2 p_1,l b_1 p_2)=1}}
     \xi(h,p_1,p_2)e_{l b_1 p_2}(a h e f\overline{h_0 b_2 p_1})\right|^2
 \ll \frac{N^2P^4}E X^{-c_2}
 \tag{1351}
$$
を示せばよい。$\xi\prec1$ は任意で、初めの素数の範囲、彩色の条件を含む。実際、もとの和には $M/(R P^2)$ が掛かり、Cauchy–Schwarz で $N/\sqrt E$ と $\sqrt{\mathcal Z}$ を掛ける。$X^{O(\sigma)}$ の損失は許す。

## 245.2　開いた和

二組をダッシュで区別する。
$$
 k=\frac{h p'_1 p'_2-h'p_1p_2}{(p_2,p'_2)} .
$$
$k=0$ は $\prec H P^2$ 組。$h,p'_1,p'_2$ を固定して $p_1p_2\mid h p'_1p'_2$ とすればよい。従って対角は $\prec F N^2 H P^2/E$ で、$F H/P^2\ll X^\sigma N/(M E)$ により節約できる。ここで $\eta$ を $\sigma$ の固定倍より大きく選ぶ必要がある。

$k\ne0$ に対し
$$
 \rho=h_0 p_1 p'_1,\qquad s=l[p_2,p'_2],\qquad y=|a e f k|.
$$
合成位相は $e_{s b_1}(\pm y\overline{\rho b_2})$。色が違うので $(\rho,s)=1$ であり、$(e,g)=1$、合成した条件は $(e\rho b_2,s b_1)=1$ で表せる。二つの符号を分け、負の側は共役を取る。$b_1,b_2$ に対する係数を除き $y,\rho,s$ にまとめた重みを $B_{y,\rho,s}$ とする。Li (35) と同じく
$$
 \sum |B_{y,\rho,s}|^2\prec F H^2 P^4 .
 \tag{1352}
$$
実際、$y,\rho,s$ を固定すれば $f,k$ と四つの素数の選び方は $\prec1$ 通り。固定した四つの素数と $k$ に対して $h,h'$ の選び方は
$$
 \ll 1+H (p_1p_2,p'_1p'_2)/P^2 .
$$
同じ $k$ を与える差が一つの格子上にあるからである。最大公約数は四つの素数全体で平均 $\prec1$ である。各四つ組で $k$ に関する選び方の合計は $\ll H^2$ であり、$H\ll P^2$ から (1352) が従う。

## 245.3　Kloosterman 和の評価

$b_1,b_2$ の共通の単元剰余類 $u\bmod e$ を固定する。Lichtman Theorem 1.8 で $a$ に相当するものを 1、$q_0=e,\ c_0=d_0=u$ とする。第242.1節と同様に滑らかな重みと二進分割を使う。同定理の長さを順に
$$
 C_0,D_0\ll N,\qquad Y\ll |a| E F H P^2
 \ll X^{O(\sigma)}(N/M) P^4,\qquad
 R_1,S_1\ll X^{O(\sigma)}P^2
$$
とする。$\theta=7/32$、$N/M\ll1$ とし、$X^{O(\sigma+\eta)}$ を許すと (1.9) の各項は
$$
 \begin{aligned}
 C_0 S_1(Y+R_1 S_1)(C_0+D_0R_1)+Y R_1 S_1 &\ll N^2 P^8,\\
 D_0^2 Y R_1 &\ll N^2P^6,\\
 C_0 S_1 (C_0 D_0\sqrt{R_1})^{2\theta}
   (Y+R_1S_1)^{1-\theta}(C_0+D_0 R_1)^{1-2\theta}
 &\ll N^{2+2\theta}P^{8-6\theta}.
 \end{aligned}
$$
$u$ について足す損失も $O(E)$ なので非対角全体は
$$
 \prec X^{O(\sigma+\eta)}\sqrt F\, H P^2
    (N P^4+N^{1+\theta}P^{4-3\theta}).
$$
$N^2P^4/E$ で割り $MN\asymp X$ を使うと、$X^{O(\sigma+\eta)}$ を除いて
$$
 (\sqrt{N R}\,P^4+N^{1/2+\theta}\sqrt R\,P^{4-3\theta})/X.
$$
$x=\ell(RP)\le.527$ だから、分子の指数は順に
$$
 (v+x)/2+3.5 b\le .9685,\qquad
 (1/2+\theta)v+x/2+(3.5-3\theta)b\le .9925625.
$$
よって $\eta$ を十分小さくし、$\sigma$ をその後さらに小さくすれば (1351)、(1350) が従う。$j$ の逆オイラー関数の和を取って (1349) を得る。$\square$
