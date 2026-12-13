# 273　両方の周波数を残すと $5/8$ 近くまで届く

第271章では二つの周波数の差を取り、その値ごとの二乗和を用いた。実際の二つの周波数の重みは滑らかである。差を周期化してもう一度変換すると、二つの合同式を満たす位相しか出てこない。これをレベル平均に使う。

**補題273.** 任意の小さい固定 $\epsilon>0$ に対して (1455) の長さの指数を
$$
 1/2-\epsilon,\qquad 1/8-\epsilon
 \tag{1467}
$$
に換えた (1456) が成立する。$c$ は $\epsilon$ に依存してよい。

## 273.1　二つの指数和を同時に使う形

使用する解析的入力を分離する。A. Pascadi, [Sums of Kloosterman fractions and applications](https://arxiv.org/abs/2611.34917v1) の Lemma 2.10、Theorem 4.1、Corollary 4.5 とそれぞれの証明を使う。最後の系において片方の係数は一つの $m$ にしか載っていない。ここでは**両方**を滑らかな指数和にするので、必要な変更点を述べる。

$R,S,M,N,C\gg 1,\ Q=RS,\ M,N\ll Q,\ MN\ll RS^2C^2$ とする。全て $X^{O(1)}$ 以下で、以下 $X^{O(\sigma)+o(1)}$ 倍までを $\lesssim$ と書く。$\sigma>0$ は任意に小さい固定数。$q=rs,\ r\asymp R,\ s\asymp S,\ (r,s)=1$ とし、$t\bmod q$ ごとに非負の重み $w_{r,s,t}$ を与える。$1\le |k|\le X^\sigma$。以下の二つの条件を課す。
$$
 \begin{split}
 \sum_t w_{r,s,t}&\lesssim A_0,\\
 \sum_{r,s,t:\ (x-jt)(y+jt)\equiv1\bmod{jrs}}w_{r,s,t}
 &\lesssim A_0
 \quad(j\nmid k(x-1),\ j\nmid k(x+1)).
 \end{split}
 \tag{1468}
$$
$x,y$ は整数、$j$ は正整数で、いずれも絶対値が $X$ の所要固定冪以下の範囲でよい。$F$ は正の三変数について固定のコンパクト集合内の滑らかな関数。組ごとに変えてよいが、任意の固定階の微分は一様有界とする。$S(a,b;l)$ を通常の Kloosterman 和とする。二つの符号は自由で
$$
 \begin{split}
 &\sum_{r,s,t}w_{r,s,t}\left|
 \sum_{\substack{c,m,n>0\\(c,r)=1}}
 \frac1c F(m/M,n/N,c/C)e(tm/q)
 S(\pm m\bar r,\pm n;sc)\right|\\
 &\qquad\lesssim A_0 Q\, S\sqrt{R M N}
    \left(1+\frac{RS^2 C^2}{MN Q^2}\right)^{7/64}.
 \end{split}
 \tag{1469}
$$
$\lesssim$ に吸収できる倍率まで $M,N\ll Q$ を緩めてもよい。

**詳細。** まず Theorem 4.1 の (4.2) の右辺で重み総量を上界 $A_0 Q$ にし、その定理の指数パラメータに $Q$ を入れる。条件 (4.3) で用いる最大値の制約は $j\nmid k(x\pm1)$ の形に緩める。この場合でも結論が通る。実際、同論文の二次元 Poisson 変換後、$j\mid k(x\pm1)$ の分だけを別に扱う。$x$ が取り得る法 $j$ の剰余数が符号ごとに $(j,k)\le X^\sigma$ になるだけで、$y$ は法 $jq$ で高々一つ。残りは (1468) の第二式を使う。重み総量は、同論文の証明の全箇所で上界を代入できる。位相が 0 の側には $r,s$ ごとに重みの和を載せ、$j\nmid x\pm1$ を使う。その場合 $q\mid xy-1\ne0$ より必要な最大値は約数評価と第一式だけで $\lesssim A_0$。この議論は $t$ の符号を変えても通る。

Corollary 4.5 の証明同様、一般化された法は $s\sqrt r\,c$。従って外へ $O(S\sqrt R)$ を出す。二つのカスプは $\infty,1/s$ で、$r,s$ が互いに素なので後者にも同じ評価が成り立つ。具体的には Atkin–Lehner 行列
$$
 r^{-1/2}\begin{pmatrix}r&b\\rs&rd\end{pmatrix},\qquad rd-sb=1
$$
は $\infty$ を $1/s$ に送り、$\Gamma_0(rs)$ を正規化し、正規直交基底を他の正規直交基底に送る。スケーリング行列はこれを用いる。カスプの役割は $S(m\bar r,n;sc)=S(n\bar r,m;sc)$ で入れ換えてよい。

同系の二変数の反転を三変数にする。$F(x,y,\sqrt{xy}/z)$ を $x,y$ について Fourier 反転し、元の台で 1 の固定の滑らかな切断をそれぞれに置く。Bessel 変換に渡る関数は $z=s\sqrt r\,C\sqrt{mn}/(c s\sqrt r\,\sqrt{MN})$ の関数で、二つの Fourier 変数について任意の冪で減衰する。各列に加わる滑らかな指数因子の微分費用は多項式なので、絶対積分できる。正則部分、連続部分および非例外的 Maass 形式では同系で使う通常のスペクトル大篩を両側に適用する。片方が単項のときの因子 $1+\sqrt{\kappa M}/Q$ はここでは $(1+M/Q)M$ となる。もう片方は $(1+N/Q)N$、$MN/(RS^2C^2)\ll1$ なので、平方根の積と総量だけでよい。

例外的固有値 $1/4-\theta_f^2$ では Bessel 変換の費用
$$
 1+\left(\frac{RS^2C^2}{MN}\right)^{\theta_f}
 \ll Q^{\theta_f}Q^{\theta_f}
 \left(1+\frac{RS^2C^2}{MNQ^2}\right)^{7/64}
$$
を使う。最後を外に出し、$r,s,t,f$ 上で重みごと Cauchy–Schwarz を使う。先の (4.2) の変更版をそれぞれに使えば、平方和は $\lesssim A_0QM,\ A_0QN$。各絶対値内の単位複素数と Fourier 反転の係数は一様上界で取り去れるため、二つの大篩で扱う列はそれぞれ固定の切断と周波数を用いることに注意する。これで (1469) が出る。


## 273.2　周期化の係数

第271.2節を (1458) まで使う。周波数 $h$ は滑らかに二進分割し、$\widehat g$ は同節の Mellin 反転で分離する。反転の変数は $X^\sigma$ 以内に切り、有界重みと $X^{O(\sigma)}$ の微分費用を許す。具体的には滑らかな $h/J$ の重みに $(|h|/J)^{i\tau}$ が掛かる形で、$|\tau|\le X^\sigma$、残りは任意の負冪。$1\ll J\ll H$。逆変換後の法 $W$ の位相は $e_W(b_*h)$、$b_*$ は固定整数である。平方を開いて同様に $h'$ の長さを $J'$ とする。$H\lesssim DE/X$ で、$H/B_0\ll X^{-2\epsilon+3\sigma}$。$A=0$ の部分は第271章で済む。

$a=uv,\ a'=u'v'$ と置き、$(u,u')\asymp G_1,\ (v,v')\asymp G_2$ に分ける。$g_0=(a,a')=(u,u')(v,v')\asymp G=G_1G_2$。同じ色を割り当てられた側だけに共通因子が現れる。次のように同時に約分する。
$$
 \begin{split}
 r=W[u,u']\asymp R=W U^2/G_1,\quad
 s=[v,v']\asymp S=V^2/G_2,\\
 q=rs=W[a,a']\asymp Q=W B_0^2/G,\quad
 m_0=-k(h a'-h'a)/g_0.
 \end{split}
 \tag{1470}
$$
(1458) の位相は $e_{s e_0}(m_0\overline{r d_0})$ になり、互いに素の条件は変わらない。分母の $s$ の約分には位相の分子との普通の約分を使い、$r$ の約分には逆元を使う。

$|m_0|\ll |k|H B_0/G<q/4$。整数 $m_0$ の係数を、零も含め一度法 $q$ に周期化する。$e(t m_0/q)$ の係数の絶対値は
$$
 \frac1q
 \left|\sum_h w_1(h/J)e\left(\frac{b_*h}W+\frac{kth}{Wa}\right)\right|
 \left|\sum_{h'} w_2(h'/J')e\left(\frac{b_*'h'}W-\frac{kth'}{Wa'}\right)\right|.
 \tag{1471}
$$
$w_i$ は上記の滑らかな重み。従って $\lesssim JJ'/Q$ であり、任意に小さい冪誤差を除いて
$$
 kt\equiv l\bmod a,\quad kt\equiv l'\bmod a',
 \qquad |l|\lesssim B_0/J,\quad |l'|\lesssim B_0/J'
 \tag{1472}
$$
のときだけ残る。実際、Poisson 変換から $b_*a+kt$ が法 $Wa$ で $O(X^{2\sigma}Wa/J)$ 以内にある場合だけ残せる。もう一つも同様。二つの合同式が両立すれば $t\bmod q$ は高々 $W|k|$ 通り。

固定した $r,s,t$ でこれらの上界を足したものを (1468) の重みとする。$r,s$ が決まれば四因子は $X^{o(1)}$ 通り。従って第一式は $A_0=G$ で満たされる。第二式の $x,y,j$ を固定する。(1472) と (1468) の合同式から
$$
 a\mid(kx-jl)(ky+jl)-k^2,\quad
 a'\mid(kx-jl')(ky+jl')-k^2 .
$$
右辺がゼロになると、例えば $z=x-jl/k$ が $z+1/z=x+y$ を満たす有理数となる。有理根定理から $z=\pm1$ となり $j\nmid k(x\pm1)$ に反する。よって $l,l'$ を決めれば $a,a'$ は $X^{o(1)}$ 通りで、第二式も同じ $G$ でよい。これが差の二乗和だけを使う場合にない節約である。

## 273.3　残る長さ

$d_0$ を滑らかな重みで Poisson 変換する。$c=e_0$ と書く。法 $sc$、$(c,r)=1$、外の係数は $D_0/(sc)$、内側に $S(m_0\bar r,n;sc)$ が出る。$n=0$ の場合は Ramanujan 和である。この部分を直接抑えるには、固定した $u,v,u',v',h,h'$ に対して
$$
 \sum_{c\asymp C}\frac{D_0}{sc}(m_0,sc)
 \le\frac{D_0}{s}(m_0,s)\sum_{c\asymp C}\frac{(m_0,c)}c
 \le D_0 X^{o(1)}
$$
を用いる。これを $O(H^2 B_0^2)$ 倍すると目標 $DE B_0$ との比は $\lesssim H^2 B_0/(U E)= H^2 V/E$。$H\lesssim DE/X$ より $\lesssim X^{2(5/8)+(5/8)+(1/8)-2-7\epsilon}$ となる。$m_0\ne0$ の条件をここで使った。

残りは $m=|m_0|$ と $|n|$ を滑らかに二進分割する。符号を固定し、長さは
$$
 M\lesssim H B_0/G,\qquad N\lesssim SC/D_0= E B_0/(D G_2).
 \tag{1473}
$$
いずれも $\lesssim Q$。後者では $E\le D,\ G_1\ll B_0$ を用いた。また $MN/(RS^2C^2)\lesssim1/X$。$m$ について (1471) を戻すとき、切断には $m<q/2$ を確実に満たす区間だけを使う。$m=0$ は含まない。これは整数 $m$ の元の係数を正確に再現する。(1469) の $F$ の条件は滑らかな外側の重みとその Fourier 変換から満たされる。$\widehat g$ の代わりにここで変換するのは Cauchy–Schwarz 後の固定の滑らかな上界である。

(1469) に $D_0/S$ を掛け、$A_0=G$ を代入し、(1473) の上限を入れる。右辺は $MN$ に関して単調増加、$R,Q$ の $W$ は許した費用に入る。目標との比は
$$
 \frac{G Q D_0 \sqrt{RMN}}{DE B_0}
 \left(1+\frac{RS^2 C^2}{MN Q^2}\right)^{7/64}
 \ \lesssim\ \frac{B_0^2}{G\sqrt X}
 \left(1+\frac{X G^2}{B_0^4}\right)^{7/64}.
 \tag{1474}
$$
上限代入では $H$ も $DE/X$ にするとよい。最後は $B_0\ll X^{1/4-2\epsilon},\ G\ge1$ なので $\ll X^{-4\epsilon(1-7/32)}$。$\sigma$ を十分小さくすれば全費用を含めても冪が残る。これで (1467) が示された。$\square$

**制約。** 最後の障害は (1474) の $B_0^2/\sqrt X$ である。固有値予想を置いてもこの項が残る。短い二因子の積は一方で $H$ より大きく必要になる。両方の約数の長さの積に対し $X^{5/4}$ がこの証明での境になる。
