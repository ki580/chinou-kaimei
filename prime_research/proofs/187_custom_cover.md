# 187　指定位置の集合に小さい穴がたくさんあっても、ほぼ同じ対数の候補を残せる

## 187.1　補題

$L=\log X,\ v=\log L$。任意の固定 $A\ge1,\ \alpha,\delta>0,\ 0<\xi<1/10$ に対し、$c>0,\ k_0$ がある。
$$
 x=\alpha L,\quad G_+=L v^2\frac{\log\log v}{(\log v)^2},
 \qquad H=\lfloor cG_+\rfloor .
$$
第186章の $q\le L^A,\ Z,\ W_0$ を使う。整数位置の任意の集合
$$
 \mathcal A\subset[-H,H],\quad k=|\mathcal A|\ge k_0,
 \quad (u+s,q)=1\quad(s\in\mathcal A)
$$
が与えられたとする。十分大きい全ての $X$ で、$b\equiv u\bmod q$ となる $b\bmod W_0$ が存在して
$$
 \mathcal R=\{s\in[-H,H]\cap\mathbb Z:(b+s,W_0)=1\},
 \qquad |\mathcal R|\le\delta L,\qquad
 |\mathcal A\cap\mathcal R|\ge k^{1-\xi}.
 \tag{1109}
$$
さらに、任意に固定した $D_0$ に対し、$k\le v^{D_0}$ で $\mathcal A$ 自身が許容集合なら $\mathcal A\subset\mathcal R$ にできる。許容とは全ての素数 $p$ で少なくとも一剰余を占めないことを言う。$c$ は $D_0$ に依存してよい。

## 187.2　小素数の剰余を自由に選べる前処理

$D_0>10/\xi$ に増やし、$D>D_0+100$ を固定する。
$$
 w=v^D,\qquad z=\exp\left(\frac{\log x\,\log_3 x}{20\log_2 x}\right).
$$
まず $1\le h\le 6H$ を考える。$p\le w,\ p\nmid Z$ で任意の一剰余 $a_p$ を覆い、$z<p\le x,\ p\nmid qZ$ で 0 を覆う。残る個数は剰余の選択に関係なく $\ll H/v$。この一様性を確認する。

$z$ より大きい $qZ$ の素因数で $x$ 以下のものの倍数は $O(H(1+\log q)/z)=o(H/v)$ なので除く。$z$ 以下の素因数のみの数は第166.2節の Rankin の評価で $O(H/v^3)$。従って残りは
$$
 h=j r,\qquad r>x\text{ は素数},\qquad j\le 6H/x<w .
$$
$p\le w,\ p\nmid Z$ で $a_p=0$ なら $p\nmid j$ が必要。$a_p\ne0$ のものを $\mathcal D$ とする。$p\in\mathcal D,\ p\nmid j$ なら $r$ は 0 に加えて一つの非零類を避ける。$y=6H/j\ge x$ として、該当する $r$ の個数は
$$
 \ll \frac{y}{\log y}
 \prod_{\substack{p\in\mathcal D\\ p\nmid j,\ p>2}}
       (1-1/(p-1)).
 \tag{1110}
$$
例えば Selberg 上界篩で、$p\le y^\beta$ について 0 と上記の類を除けばよい。$\beta>0$ は十分小さい絶対定数で $w<y^\beta<x$。$2$ では 0 のみを除いて上界を取る。各 $p$ の除外数を $\nu_p\le2$ とすると、篩の分母
$$
 \sum_{d\le y^{1/10},\ d\mid\prod_{p\le y^\beta}p}
          \prod_{p\mid d}\frac{\nu_p}{p-\nu_p}
 \gg\prod_{p\le y^\beta}(1-\nu_p/p)^{-1}
$$
は、制限のない積で $p$ を選ぶ確率が $\nu_p/p$、$\log d$ の平均が高々 $(2\beta+o(1))\log y$ であることから従う。通常の最適 Selberg 係数の絶対値は $1$ 以下で、端数の誤差は $O(y^{1/5+o(1)})$（各法で高々 $2^{\omega(d)}$ 類）。Mertens の評価で (1110) を得る。

(1110) の積は
$$
 \ll \frac{j}{\varphi(j)}
       \prod_{p\in\mathcal D,\ p>2}(1-1/(p-1))
$$
以下。許される $j$ の素因数は $\mathcal D$ か $Z$ だけなので
$$
 \sum_{j\ {\rm allowed}}\frac{j/\varphi(j)}{j}
 \ll\prod_{p\in\mathcal D}\left(1+\frac{p}{(p-1)^2}\right).
$$
二つの積を掛けた因子は各奇素数で $1+O(p^{-2})$ である。これで合計は $\ll H/v$。ゼロを覆わない小素数を多くしても、その分だけ大素因数 $r$ に新しい制限が付くことが要点である。

## 187.3　指定が少数の場合

$k\le v^{D_0}$ とする。$\mathcal A$ が許容集合なら全てを、一般には $\gg k/\log(2k)$ 点からなる許容部分集合 $\mathcal A'$ を残す。後者は $p\le k$ を順に見て最少点数の類を捨てればよい。$p>k$ で自動的に許容される。$k_0$ を大きくすれば $|\mathcal A'|\ge k^{1-\xi}$。

$h=2H+s$ とする。$p\mid q$ では $a_p=2H-u$、すなわち $b\equiv u\bmod q$ が要求する類を覆う。それ以外の $p\le w,\ p\nmid Z$ で $\mathcal A'$ の移した点を避ける類を選ぶ。$z<p\le x,\ p\nmid qZ$ は 0 を覆うが、指定点とぶつかるものだけ避ける別の剰余に変える。変更は $O(kv)$ 個以下で、増える点数は $O(kv(1+H/z))=o(H/v)$。第187.2節を使える。

残りの $w<p\le z,\ p\nmid qZ$ では指定点とぶつからない剰余から独立一様に一つを選び覆う。指定外の任意の $h$ について、指定点のどれかと合同になる $p$ は $O(kv)$ 個以下。それ以外では残存確率が $1-1/p$ 以下。従って残存確率は
$$
 \le (1+o(1))\sigma,\qquad
 \sigma=\prod_{\substack{w<p\le z\\p\nmid qZ}}(1-1/p)
 \asymp_D \frac{(\log v)^2}{v\log\log v}.
 \tag{1111}
$$
実際、指定との衝突分も $qZ$ を除いた影響も指数に $O((k+1)v/w)$ まで。未被覆数の期待値は $\ll_D \sigma H/v+k\ll_D cL+o(L)$。適切な実現を選び、中国剰余定理で $b\equiv2H-a_p\bmod p$ と $b\equiv u\bmod q$ を合わせる。

## 187.4　指定が多数の場合

$k>v^{D_0}$。平行移動 $h=t+s$ を $2H\le t\le5H$ で選び、$\mathcal A$ の中で $h$ 自身が素数のものを $\gg k/v$ 個にする。各 $s$ に対して長さ $3H$、両端が $H$ と $6H$ の間の区間に素数が $\gg H/v$ 個あることを用いて $t$ で平均すればよい。これらの素数は全て $x$ より大きい。

$p\mid q$ では $t-u$ を、それ以外の $p\le w$ または $z<p\le x$ で $p\nmid Z$ なら 0 を覆う。移した指定のうち素数であるものは全て残る。第187.2節により全体の残りは $\ll H/v$。$w<p\le z,\ p\nmid qZ$ では制限なしで独立一様に一剰余を覆う。未被覆総数の期待値は先と同様 $\ll_D cL$。従って $c$ を小さくすれば $|\mathcal R|\le\delta L$ となる確率は $3/4$ 以上。

素数である指定点の残存数の平均 $M$ は $\gg_D k\sigma/v$。異なる二点の同時生存確率は $\le\sigma^2(1+O(v/w))$。衝突するのは二点の差の素因数だけで、各衝突の倍率は $(1-1/p)^{-1}$ だからである。従って分散は $M+O(M^2v/w)$ 以下。確率 $1-o(1)$ で $M/2$ 個以上残り、$D_0>10/\xi$ なのでこれは $k^{1-\xi}$ 以上。$b\equiv t-a_p\bmod p$ と $b\equiv u\bmod q$ を合わせて (1109) を得る。$\square$

**使った情報。** 最後の選択では桁数の多くて多項式程度までの素数の分布を用いた。そこに実際の巨大な $n+s$ の素数性は含まれていない。$\mathcal A$ が例えば全て偶数でも、疎な非周期集合でも同じ証明である。
