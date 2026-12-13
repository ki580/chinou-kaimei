# 219　ずれを一つの指標和に入れる

第217章の幅の制約を広げる。平方根より長い法は次の三章では使わない。その代わり、窓の幅に応じて導手とずれを**同時に**扱う。第219章から第221章までで一つの証明になる。

## 219.1　補題

$0<\epsilon<1/100$ を固定する。$1\le H=X^\delta$ とし、$z,R$ を
$$
 \delta\le1/3-4\epsilon,\qquad
 X^\epsilon H\le R < z \le X^{(1-\delta)/2-\epsilon}
 \tag{1254a}
$$
の範囲に置く。$B$ を (1232) のうち $m=1_{R<r\le z}$ のものとする。$g$ は正の実軸の固定コンパクト集合に台を持つ滑らかな関数である。

**補題219.** 以下のいずれかで、ある $c_\epsilon>0$ があり
$$
 \left|\sum_{0<|k|\le H} u_k\sum_y\theta(y)g(y/X)B(y+k)\right|
 \ll X^{1-c_\epsilon}.
 \tag{1256a}
$$

1. $\delta\le1/4-\epsilon$、係数 $|u_k|\le1$ は任意。
2. $u_k=w(k/H)$、$w$ は $[-1,1]$ に台を持つ滑らかな関数。$\delta$ は (1254a) の範囲全体。

固定関数は有限階の導関数の上限にのみ依存して使える。下記での任意の小さい損失 $X^\eta$ は $\epsilon$ を先に決めてから吸収する。

## 219.2　単元上での分解

法 $r=t s$ を平方因子なしとする。$\chi$ を法 $t$ の原始指標とし、単元上で法 $r$ に引き上げる。$y\bmod r$ について $R_r(y+k)$ の $\chi$ 係数は
$$
 \mu(t)\frac{t}{\varphi(t)}\overline{\chi(-k)}
 \prod_{p\mid s}\frac{p1_{p\mid k}-1}{p-1} .
 \tag{1256b}
$$
$\chi(-k)=0$ の場合も含む。これは第215.2節で絶対値だけ見た量である。$y\asymp X$ が素数なら $(y,r)=1$ が自動的に満たされる。以下 $t=1$ の寄与も含めて見積もる。

$B$ の係数 $1/\varphi(ts)$ を掛ける。積の分子を $\sum_{d\mid s,\ d\mid k}d\mu(s/d)$ と開く。$k=\pm d j,\ 1\le j\le K=H/d$ として $d\le H$ だけでよい。$s,d$ を先に固定する。$t\asymp T$ の一つの二進区間からの寄与の絶対値は
$$
 \ll X^{o(1)}\frac{d}{s^2}
 \frac1T\sum_{t\asymp T}\sum_{\chi\bmod t}^*
 \left|\sum_y \theta(y)g(y/X)\chi(y)\right|
 |C(\chi)|,\qquad
 C(\chi)=\sum_{1\le j\le K}v_j\overline{\chi(j)}.
 \tag{1256c}
$$
$|v_j|\le1$ または $v_j=w(\pm j/K)$、符号ごとに扱う。ただし**滑らかな場合には正負を合わせて** $C(\chi)=\sum_{j\in\mathbb Z}w(j/K)\overline{\chi(j)}$ とし、$t>1$ では $j=0$ は自動的に 0 とする。これは $d$ と $-1$ の指標値を外すことで正確にできる。$t=1$ だけは $j=0$ を除く。法 $t$ の制限は絶対値を取った後に外してよい。空でない部分に限るので
$$
 R/(2s)<T\le z,\qquad K=H/d\le H .
 \tag{1256d}
$$
$t=1$ または $T\le X^{\epsilon/4}$ のときは自明な $X^{1+o(1)}T K$ を $d/s^2$ の後に使う。後者の総和は
$$
 \ll X^{1+o(1)} TH\sum_{s>R/(2T)}\tau(s)/s^2
 \ll X^{1+o(1)} T^2 H/R\ll X^{1-\epsilon/2+o(1)} .
$$
以後 $T>X^{\epsilon/4}$。$\theta$ を $\Lambda$ に置き換える費用は (1256c) の $d/s^2$ の後で $O(X^{1/2+o(1)}T K)$。$s,d$ を足すと $X^{1/2+o(1)} zH$ とするだけでは足りない。原始指標の大篩を $C$ に適用すれば代わりに
$$
 X^{1/2+o(1)}\sqrt{(T^2+K)K}
 \ll X^{1+o(1)-\epsilon}+X^{5/6+o(1)}
$$
を使える。$\sum_{s\le z}s^{-2}\sum_{d\mid s}d\ll L^2$ である。従ってこの置き換えも許される。

## 219.3　Heath-Brown の分解

第200.3節の分解と Mellin 反転を使う。長い因子が $X^{2/3}$ を超えるときは、その因子について Pólya–Vinogradov と部分和分で $X^{o(1)}\sqrt T$。残りの積 $M\ll X^{1/3}$ と $C$ に通常の大篩を使うと、(1256c) の $d/s^2$ の後は
$$
 \ll X^{o(1)} T^{-1/2}\sqrt{(T^2+M)(T^2+K) M K}.
 \tag{1256e}
$$
ここで Mellin の虚部の固定冪は $g$ の変換の減衰に吸収する。両方 $T^2$ を採る項は
$T^{3/2}\sqrt{M K}\ll X^{3(1-\delta)/4+1/6+\delta/2}$、一つだけなら $\sqrt T(M\sqrt K+K\sqrt M)\ll X^{3/4}$、両方採らなければ $MK/\sqrt T\ll X^{2/3}$。十分である。

残りは二群 $m\asymp M,\ n\asymp N$、$MN\asymp X,\ X^{1/3}\ll N\ll X^{1/2}$ に分けられ、係数は $X^{o(1)}$ 以下である。一つ注意点がある。$C$ に出る指標は (1256b) では共役である。特に $\left|C(\chi)\right|$ だけ使うので、必要な側に**和全体を共役して** $\chi(j)$ の形に合わせられる。短い側の $n$ と $j$ を掛け合わせた長さ $NK$ の列にする。係数は約数関数の費用により $X^{o(1)}$。大篩で
$$
 \frac1T\sum_{t\asymp T}\sum_{\chi\bmod t}^*
 |A(\chi)D(\chi)C(\chi)|
 \ll \frac{X^{o(1)}}{T}
 \sqrt{(T^2+M)(T^2+N K)X K}.
 \tag{1256f}
$$
$A,D$ は二群の指標和である。平方根の中で $T^2$ を両方採れば $\sqrt X\,T\sqrt K\ll X^{1-\epsilon}$。一つだけなら
$$
 \ll X^{o(1)}\left(\sqrt{XMK}+\sqrt{XN}\,K\right).
$$
$\delta\le1/4-\epsilon$ ではこれも $O(X^{1-\epsilon+o(1)})$。両方採らないときの $XK/T$ は $s,d$ も足して
$$
 \ll X^{1+o(1)}\frac HT
 \sum_{s>R/(2T)}\frac{\tau(s)}{s^2}
 \ll X^{1+o(1)}H/R .
$$
従って補題の 1 が証明された。

## 219.4　滑らかな場合の長さの交換

問題になるのは $N K$ の大きさだけである。$K\le\sqrt T$ のときには (1256f) で十分である。実際 $NK\le X^{1/2+(1-\delta)/4+o(1)}$ かつ $K\le H$ なので、$\delta\le1/3-4\epsilon$ により $N K\ll X^{1-\delta-3\epsilon}$。常に $M\ll X^{2/3}$ である。

$K>\sqrt T$ のときには原始指標の Poisson 公式で $C$ を変える。位相と共役の選択を除けば絶対値は
$$
 \frac K{\sqrt t}\left|\sum_{\ell\ne0}\chi(\ell)
    \widehat w(\ell K/t)\right|.
$$
任意の小さい固定 $\eta>0$ に対し $|\ell|\le J=X^\eta T/K$ とでき、残りは任意の冪節約になる。$J<1$ ならここで終わる。引数の $t$ 依存を分離するには、$1\le v\le2$ で $\widehat w(\ell K/(Tv))$ に、そこで 1 の滑らかなカットオフを掛け、$v=t/T$ の Fourier 展開を使う。固定階の $v$ 微分は $\ell$ に一様有界であり、係数の上限が絶対可算和になる。$\ell$ の正負を分け、$n$ と $\ell$ を掛けて (1256f) を長さ $J$ で使える。

$J_0=T/K$ と書く。前の $K/\sqrt T$ を入れると上界は
$$
 \ll \frac{X^{O(\eta)+o(1)}}{T}
  \sqrt{(T^2+M)(T^2+N J_0)X K}.
 \tag{1256g}
$$
$J_0\le\sqrt T$ なので $T^2$ を一つ以上採る項は先ほどと同じ。両方採らないときは $X\sqrt{K J_0}/T=X/\sqrt T$ であり、$T>X^{\epsilon/4}$。$\eta$ を十分小さくすれば解決する。以上で補題219が証明された。$\square$

以後は式番号を整数に戻す。式 (1254a),(1256a)–(1256g) は本章の補助式である。
