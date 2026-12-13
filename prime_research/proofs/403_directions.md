# 403　軸の乱数を周波数に移す

$d,L,v,z$ は第394〜399章と同じ。$x,a$ を任意に固定し並べ替えて $a=(a',A)$ とする。以下で
$$
      \sigma=\frac{\delta}{10^5 d},\quad h=X^{-\sigma},\quad
      M\le X^{1/2+\delta/10},\qquad R=\frac{AM}{T},\quad K=R X^{4\sigma} . \tag{1865}
$$
$M$ は異なる素数 $\le P$ の積。第398章で $\eta=\delta/100$ とすれば小法・追加法を入れても積に余裕がある。$M$ は活動法と一点指定の法だけを含める。小法の全合法点の条件は点灯を調べる分子では自動である。

## 403.1　一次式による指定

$y=x-a\cdot u$ を先に固定する。活動中の各法で $c+r e_i$ が許され、$a\cdot e_i\not\equiv0$ なら、許された $y\bmod p$ について
$$
 u\equiv c+\nu_p(x-a\cdot c-y),\qquad
              \nu_p=e_i/(a\cdot e_i)\pmod p . \tag{1866}
$$
$\nu_p$ は $a\cdot\nu_p=1$ のアフィン空間に一様となる。単一の方向だけを考え、その方向が合法という条件下での周辺分布である。法の間では独立。全方向の同時非零を条件とした分布に移す際は最後に (1863) を使えばよい。既に一点を指定した法では $y\bmod p$ も一つだけなので、任意の $\nu_p$ を使い定数項を調整できる。従ってそこでも解析のため独立一様な $\nu_p$ を導入する。

CRT で合わせ、整数ベクトル $z_0,z_1$ を選んで
$$
 u\equiv z_0+y z_1\pmod M,\qquad
 a\cdot z_0=x,\quad a\cdot z_1=-1,\quad z_1\equiv-\nu_p\bmod p . \tag{1867}
$$
これは $a$ の既約性から可能。$y$ の許容単元集合は別に扱う。$e(t)=\exp(2\pi i t)$ とする。

## 403.2　切り口の格子と周波数

最後の座標以外をダッシュで表す。
$$
 \Lambda_0=\{u'\in\mathbb Z^{d-1}: a'\cdot u'\equiv0\bmod A\},
 \qquad
 \Gamma=A\Lambda_0^*=A\mathbb Z^{d-1}+\mathbb Z a'.
$$
$\det\Lambda_0=A$。射影した許容格子は $z'_0+y z'_1+M\Lambda_0$。各 $k\in\Gamma$ は $k=A n'-n_d a'$ と書け、$n\in\mathbb Z^d$ は $\mathbb Z a$ を法として一意である。$q\mid M$ に対して
$$
        k\in q\Gamma \quad\Longleftrightarrow\quad
             n\bmod q\text{ が }a\bmod q\text{ のスカラー倍}. \tag{1868}
$$
これには $q$ と $A$ の互いに素という条件は要らない。

$k$ の周波数の $y$ への係数は
$$
       \theta_k=\frac{k\cdot z_1'}{AM}
               =\frac{n\cdot z_1+n_d/A}{M}\pmod1 . \tag{1869}
$$
$p\mid M$ ごとに $n\cdot z_1\bmod p$ は $k\notin p\Gamma$ なら一様、そうでなければ一定。従って
$$
       g(k)=\prod_{p\mid M,\ k\in p\Gamma}p
$$
とすると、$\theta_k$ は間隔 $g(k)/M$ の等分点の平行移動に一様である。$k=0$ なら $g=M$。二つの周波数の差と整数倍には、$r\theta_k+s\theta_l=\theta_{rk+sl}$ を使える。

## 403.3　周波数の個数

$0<H<A$ とし $H/A=o(1)$ とする。一辺 $O_d(H)$ の任意の箱の中で、一つの $q\Gamma$ の剰余類は
$$
                         \ll_d 1+H/q \tag{1870}
$$
個の点しか持たない。実際、$\Gamma$ の独立な $j$ 個のベクトルの $j$ 次小行列式は全て $A^{j-1}$ で割れる。各列を $A n'-n_d a'$ と書いて展開すればよい。従って $\Gamma$ の最初の $j$ 個の逐次極小の積は $\gg_d A^{j-1}$。一つの点を引き $q$ で割り、通常の格子点上界 $\ll_d\prod_i(1+C_d H/(q\lambda_i))$ を適用すると (1870) になる。ここで $\lambda_i$ は逐次極小であり、上界は例えば極小に揃えた基底による箱の被覆からも出る。$\Gamma\subset\mathbb Z^{d-1}$ なので非零 $k\in q\Gamma$ では $\|k\|_\infty\ge q$。

(1864)(1865) から、$K/A=o(1)$ であり、特に
$$
 K\ll_d X^{1/4-1.8\delta},\quad K/M\ll_d X^{-1/4-1.9\delta},
 \qquad K^2/M\ll_d X^{-3\delta}. \tag{1871}
$$
$K<1$ のとき非零周波数の主要部は空であり、次章の打切りだけで十分になる。
