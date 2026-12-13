# 288　正規化した間隔の極限点集合は長い区間の少なくとも 3 分の 2 を占める

第280章 (1501) から (1503) を強くできる。$q,a$ を任意に固定し、同章の正の頻度を含む閉集合 $\mathcal S$ に対して
$$
 \boxed{\quad
 \liminf_{T\to\infty}\ \inf_{b\ge0}
 \frac{|\mathcal S\cap[b,b+T]|}{T}\ \ge\ \frac23 .
 \quad}\tag{1524}
$$
同章末の部分列、極限測度の台も同様。これと (1502) の全 $T$ での下界とは使える範囲が違う。

この組合せ論は Benatar [Goldbach versus de Polignac numbers](https://arxiv.org/abs/1505.03104v3), Proposition 1.3、同文献が言及する Merikoski の結果に基づく。開集合に限り、移動する区間に一様な証明を記す。Benatar の Proposition 1.2 は特殊な分布仮説 $EH^*[\theta]$、$\theta>2/3$ を仮定して原点からの下密度 $2/3$ を得る。本稿での解析的な要点は (1501) をこの仮説なしで出す箇所にある。

**証明。** $E=(0,\infty)\setminus\mathcal S$ は開集合で、$D=(E-E)\cap(0,\infty)$ と $E$ は互いに素。$E$ が有界なら明らかなので非有界とする。$[u,u+2a]\subset E$、$u,a>0$ を取る。$D$ も非有界なので
$$
 d_0=\inf(D\cap(u+2a,\infty))
$$
は有限であり、$(u,d_0)$ は $D$ と交わらない。任意の正整数 $m$ に対し $y=a/m$ と取る。$D$ は開だから
$$
 e_1,e_2\in E,\qquad d=e_2-e_1\in(d_0,d_0+y)
$$
を選べる。従って $d-iy\in(u,d_0)$ が $1\le i\le m$ で成り立つ。

$S=\{x\in E:\exists\,1\le i\le m,\ x+iy\in E\}$ とする。このとき
$$
 E,\qquad E+e_1,\qquad S+e_2
$$
は互いに素である。初めの集合との交わりは (1501) で排除される。後二者が交わるなら $x\in S,\ x+d\in E$ となり、$x+iy\in E$ から $d-iy\in D$ が従い矛盾する。残部 $R=E\setminus S$ については $R+iy,\ 0\le i\le m$ が互いに素。長さ $T$ の任意の区間 $J$ で、各集合を平行移動する**前**に $J$ に制限すると
$$
 2|E\cap J|+|S\cap J|\le T+e_2,\qquad
 (m+1)|R\cap J|\le T+a.
$$
よって $3|E\cap J|\le T+e_2+(T+a)/(m+1)$。$m$ を固定して $T\to\infty$、次に $m\to\infty$ とすればよい。$\square$

この形では異なる集合の上密度を加える必要がない。例えば $E$ が小数部分の属する区間 $(1/3,2/3)$ で定まる集合なら、開で和を含まず密度はちょうど $1/3$。従って (1501) と閉性だけから (1524) の係数を上げることはできない。この例が実際の素数に該当するとする根拠はない。
