# 48 補　小さい素因数が作れる最大の偏り

(399) を証明する。ここでは $Y\ge X^\delta$ の任意の固定 $\delta>0$ でよい。(396) の二つの分布は独立とする。記号 $P=L^A$、$A\ge100(B+10)$ は同じ。

## 48.6　相対エントロピーによる小さい時計の評価

各法 $p$ の一様確率空間で、任意の非負関数 $F,G$ と $p>z\to\infty$ に対し、絶対定数 $C_0$ と $s=1+C_0/z$ を使って
$$
       \mathbb E_{a,b} F(a)G(b)K_p(a+b)\le\|F\|_s\|G\|_s.           \tag{406}
$$
実際、同次性から両関数の平均を 1 にできる。$h(u)=u\log u-u+1$、$h(0)=1$ と置くと
$$
    -(u-1)(v-1)\le C(h(u)+h(v)),\qquad u,v\ge0 .
$$
同じ側なら自明。$u\le1\le v\le2$ では $h(t)\gg(t-1)^2$、$v>2$ なら $h(v)\gg v-1$ である。左辺 (406) は
$$
      1+\frac{1-\mathbb E_a F(a)G(-a)}{p-1}
       \le 1+\frac C{p-1}(\mathbb Eh(F)+\mathbb Eh(G)).
$$
$\log\|F\|_s\ge(s-1)\mathbb Eh(F)/s$ は $F$ を密度として Jensen の不等式を使えばよい。$C_0$ を大きく選べば (406) となる。積空間でも同じ式が成立する。一つの座標に適用し、残る座標で二つの $s$ ノルムを新しい関数として繰り返せばよい。非負性がここで必要である。

## 48.7　三つの範囲に分ける

以下の $z,H$ を用いる。この $H$ は解析的な短区間の長さとは独立である。

* $U\le L/\ell^5$ なら $H=U\ell(\log U)^3$ とする。$H\le L^{1/2}$ の場合は $z=U\log U$、$H>L^{1/2}$ の場合は $z=H$。
* $U>L/\ell^5$ なら $z=H=U\ell^9$ とする。

どの場合も $\log z\sim\log U$、$z\le H<P$ が十分大きい $X$ で成立する。$p\le z$ では $K_p\le(1-1/p)^{-1}$ を使い、合計の倍率は $(e^\gamma+o(1))\log U$。残りの積を
$$
       K_0=\prod_{z<p\le H}K_p,\qquad K_1=\prod_{H<p\le P}K_p
$$
とする。$W=\prod_{z<p\le H}p=X^{o(1)}$。$z=H$ なら $W=1$ である。$x,y$ を $W$ での剰余に写した密度の最大値は $(1+o(1))e^U,(1+o(1))L^B$ 以下。各 $s$ ノルムは最大値の $(s-1)/s$ 乗以下だから (406) により
$$
            \mathbb E_{f,g} K_0(x+y)
             \le(1+o(1))e^{O((U+B\ell)/z)}=1+o(1).                \tag{407}
$$

## 48.8　大きい時計は位置を選んでも増幅しにくい

$y\bmod W=b$ とし、$A_b=\sum_x f_x K_0(x+b)$ とする。$x$ の確率法則 $F_b$ に
$$
       F_b(x)=\frac{ f_x K_0(x+b)+e^{-U}/|I|}{A_b+e^{-U}}
$$
を使う。$K_0\ll_A\ell$、$U\ge\ell$ なので $F_b(x)\le e^{3U}/|I|$ である。
$$
  m=\lceil\ell\log U\rceil,\qquad r=\lceil U\log U\rceil.
$$
次が $b$ に一様に成り立つ。
$$
   \left(\mathbb E_{\substack{y\in J\\y=b\bmod W}}
          \left(\sum_x F_b(x)K_1(x+y)\right)^m\right)^{1/m}
                         \le1+o(1).                                \tag{408}
$$
外側は制限した整数の一様平均である。

**まず $x_1,\ldots,x_m$ を固定する。** 各 $p>H$ に対し $\nu_p$ をこれらの異なる剰余の数とする。繰り返しも許す。すると
$$
 \begin{split}
    \mathbb E_{\substack{y\in J\\y=b\bmod W}}
                 \prod_{i=1}^m K_1(x_i+y)
     &\le \prod_{H<p\le P}(1-\nu_p/p)(1-1/p)^{-m}+o(1)\\
     &\le \prod_{i<j} G(x_i-x_j)+o(1),\\
     G(a)&=\prod_{\substack{H<p\le P\\p\mid a}}(1+2/p).
 \end{split}                                                       \tag{409}
$$
一行目は高々 $\lceil\ell^4\rceil+2$ 段での包除による。実際 $\sum\nu_p/p\ll_A m\log\ell$、正規化の積は $\exp(O_A(m\log\ell))$ 以下。独立剰余なら切断の誤差は最初に落とした次数 $j$ に対し $(\sum\nu_p/p)^j/j!$ 以下で、この正規化を掛けても $o(1)$。各段の各合同式の端数は $O(W/Y)$、総数 $\le (2mP)^{O(\ell^4)}=X^{o(1)}$。二行目は $1-\nu_p/p\le(1-1/p)^{\nu_p}$ と $m-\nu_p\le\#\{i<j:p\mid x_i-x_j\}$ を使った。

**$U\le L/\ell^5$ の場合。** 任意の $a\in I$ に対して
$$
 \begin{split}
     \mathbb E_{x\in I}G(x-a)^{mr}
       &\le \prod_{H<p\le P}(1+h_p/p)
              +|I|^{-1}\prod_{H<p\le P}(1+h_p),\\
              h_p&=(1+2/p)^{mr}-1.
 \end{split}
$$
全て非負の約数展開だから $x=a$ も含めてよい。$mr/H=O(1/\log U)$ なので $h_p\ll mr/p$、一つ目の積は $\exp(O(mr/H))$。二つ目の積は $\le\exp(O_A(mr\log\ell))=X^{o(1)}$。よって最大値の制約と Hölder により
$$
           \mathbb E_{F_b}G(x-a)^m
                \le e^{3U/r}\left(\mathbb E_{x\in I}
                                   G(x-a)^{mr}\right)^{1/r}
                \le 1+o(1)
$$
である。$x_i$ を独立に $F_b$ から採り、(409) の右辺で最後の $x_i$ を平均する。$j<i$ の因子それぞれに指数 $m$ の Hölder を適用し、空きは 1 で埋めれば一回に $1+o(1)$ の上界で済む。これを繰り返して $m$ 乗根を取ると (408) を得る。

**$U>L/\ell^5$ の場合。** 相等しい $x_i$ が二つでもある確率は $\le m^2e^{3U}/|I|=X^{-1+o(1)}$。その場合には (409) の左辺を $(O_A(\ell))^m$ で抑える。それ以外では
$$
        \log G(x_i-x_j)\ll\frac{L}{H\log H}
$$
が確定的に成り立つ。$H>L\ell^4$ なので $m L/(H\log H)=o(1)$。全対で足し $m$ 乗根を取って (408) が従う。

## 48.9　平均を戻す

$\mu_b$ を一様な $J$ の $b\bmod W$ の質量、$\bar g_b$ を同じ剰余で $|J|g_y$ を平均したものとする。剰余ごとに (408) と Hölder から
$$
 \mathbb E_{f,g}K_0(x+y)K_1(x+y)
     \le (1+o(1))L^{B/m}
             \sum_b\mu_b\bar g_b^{\,1-1/m}(A_b+e^{-U}).
$$
$L^{B/m}=1+o(1)$、また $t^{1-1/m}\le L^{2/m}(t+L^{-2})$。$A_b\ll_A\ell$ なので右辺は $(1+o(1))\mathbb E_{f,g}K_0(x+y)+o(1)$ 以下。これで (407) と合わせて (399)、従って (397) を得た。$\square$

この証明で計算能力は制限していない。$x$ の集団を決める手続きにどれだけ過去や未来の素数情報を使っても、(396) と独立性さえ保てばよい。$y$ を決めるときに $x$ の値そのものを明かすと独立性はなくなり、適用できない。
