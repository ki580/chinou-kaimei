# 262　素数を一つの波で見る分母の上限

区間の和をずれの和に開いた第219章には幅 $X^{1/3}$ で下界が消えるという限界がある。次に、長い区間の左右の端に残る周期性を直接読む。まず使う既存の入力を明らかにする。$L=\log X,\ e(t)=e^{2\pi it}$ とする。

正の実軸上の固定コンパクト集合に台を持つ滑らかな $g$ と、素数上での重み $\theta(y)=1_{\mathbb P}(y)\log y$ に対し
$$
 E_r(a;g)=\sum_y\theta(y)g(y/X)
     \left(e(ay/r)-\frac{\mu(r)}{\varphi(r)}\right),\qquad (a,r)=1.
$$
平方因子のない $r$ に限る。$r$ は素数より小さいので括弧は単元上で平均 0 である。

**補題262.** $X^{1/4}\le R\le X^{1/3}/L$ なら、$\flat$ は平方因子なしへの制限として
$$
 \frac1X\sum_{R<r\le2R}^{\flat}\max_{(a,r)=1}|E_r(a;g)|
 \ \ll_g\
 \left(\frac{LR}{X^{1/3}}\right)^{1/2}
 +\left(\frac{LR}{X^{1/3}}\right)^{3/2}+o(1).
 \tag{1418}
$$
有限個の導関数上限に関して一様であり、$o(1)$ に対する定数の実効性は求めない。定数の項を $X\int g$ に基づく値に置き換えても同じである。$g$ を $L g(u)/\log(Xu)$ に替えた版も使う。

## 262.1　方針

第248.3節で使った単元上の加法指標の展開により、原始導手 $t\mid r$ の各係数は絶対値 $\sqrt t/\varphi(r)$ である。$r=ts$ として $s$ で和を取ると
$\sum_{Y<s\le2Y}1/\varphi(s)\ll1$ が使える。これは $s/\varphi(s)=\sum^\flat_{d\mid s}1/\varphi(d)$ による。従って (1418) 左辺に $X$ を掛けたものを、$1<t\le2R$ 上の
$$
 \ll\sum_{t}\frac{\sqrt t}{\varphi(t)}
 \sum_{\chi\bmod t}^*
     \left|\sum_y\theta(y)g(y/X)\chi(y)\right|
 \tag{1419}
$$
で上から抑えられる。星は原始指標。$t\le L^{20}$ は Siegel–Walfisz で $o(X)$。それより大きい部分は $T<t\le2T$ に切る。$\theta$ を $\Lambda$ に変える費用は全体で $O(\sqrt X R^{3/2})$。実際、平方の重みの和は素数定理で $O(\sqrt X)$、より高い冪も同様で、$\sum_{t\le2R}\sqrt t\ll R^{3/2}$。

## 262.2　Vaughan の恒等式

$D=X^{1/3}$ とし、Dirichlet 畳み込みを $*$、定数列を $1$ と書く。
$$
 \Lambda=\Lambda_{\le D}+\mu_{\le D}*\log
  -(\mu_{\le D}*\Lambda_{\le D})*1
  +\Lambda_{>D}*(\mu_{>D}*1).
$$
第一項は台にない。後二つの評価でも、原始指標の大篩は重み $t/\varphi(t)$ 付きで使える。

最終項では $\sum_{m\le M}|\Lambda(m)|^2\ll M L$ を使う。また
$$
 \sum_{n\le N}|(\mu_{>D}*1)(n)|^2\ll N .
 \tag{1420}
$$
ここでは $N\ge D$ としてよい。$n>1$ で $\mu_{>D}*1=-\mu_{\le D}*1$ なので、(1420) は Dress–Iwaniec–Tenenbaum の平方平均上界である。一様性を含む出典として de la Bretèche–Dress–Tenenbaum, [Remarques sur une somme liée à la fonction de Möbius](https://arxiv.org/abs/1902.09956v6) の主結果も使える。

$m\asymp M,n\asymp N,MN\asymp X,\ M,N\gg D$ で $g$ を Mellin 反転し二列を分ける。変換の絶対積分は定数である。(1419) の各ブロックは Cauchy–Schwarz と大篩で
$$
 \ll_g \sqrt{X L/T}\sqrt{(T^2+M)(T^2+N)}.
$$
$(T^2+M)^{1/2}\le T+\sqrt M$ を使う。$M,N$ の選択は $O(L)$ 通りだが、$\sqrt M+\sqrt N$ の総和は $O(D)$ である。従ってこの部分は
$$
 \ll_g \sqrt{X L/T}\left(L T^2+D T+L\sqrt X\right).
$$
$T$ も二進和にして (1418) 右辺に $X$ を掛けた上界を得る。

## 262.3　残る滑らかな因子

第二、三項はいずれも $d\asymp M\le 2D^2$ の係数 $\alpha_d$ と長さ $N=X/M$ の滑らかな因子の組である。$|\alpha_d|\le1+\log d$ は $\sum_{k\mid d}\Lambda(k)=\log d$ から従う。原始非主指標の Poisson 公式により
$$
 \left|\sum_n \chi(n)g(dn/X)(\log n)^j\right|
 \ll_{g,A} L\sqrt T (T/N)^A,\qquad j=0,1
$$
である。零周波数は消える。これは $d/M$ に滑らかな切断を掛けてその変数で 2 回まで微分しても同じである。任意に大きい固定 $A$ が取れる。$d/M$ で Fourier 展開し、各係数について $d$ の指標和に大篩、指標個数には自明な $O(T^2)$ を使う。すると (1419) のこの部分の上界は
$$
 \ll_{g,A} L^2 T\sqrt{(T^2+M)M}\,(T/N)^A.
$$
$T^2,M\ll D^2$、$T/N\ll1/L$ より、$A=10$ なら二進和も $o(X)$。これで (1418) が従う。$\square$

最後の項で $d$ ごとの絶対値を足すと、$(T/N)^A$ が対数の節約しか与えない端では不十分になる。$d$ の和を残したのはこのためである。
