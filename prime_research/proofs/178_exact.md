# 178　対数長の区間に、ちょうど指定個の素数

## 178.1　結果

$m\ge0$ を整数、$0<\alpha\le\beta<\infty$ とし、法 $q$ の既約類 $a$ を一つ選ぶ。これらを固定する。以下の両者は**全ての十分大きい $X$ で正の割合**を占める。$L=\log X$。

* $X\le n\le 2X-\beta L$ の整数を出発点とし、**全ての** $\alpha\le\lambda\le\beta$ について $(n,n+\lambda L]$ の素数がちょうど $m$ 個で、全て $a\bmod q$。出発点は $\gg X$ 個。
* 出発点自身が $a\bmod q$ の素数 $p_i$ であり、同じく全ての長さで $m$ 個が続く。さらに $m\ge1$ の場合、
$$
 p_{i+m}-p_i\le \tfrac13\min(1,\alpha)L,\qquad
 \min_{1\le j\le m}(p_{i+j}-p_{i+j-1})\ge\tau L,\qquad
 p_{i+m+1}-p_i>\beta L
 \tag{1075}
$$
となる。$m=0$ は最後の不等式だけを使う。$\tau>0$ は固定である。出発点は $\gg X/L$ 個。

左向きでもよい。$\log X$ の代わりに $\log n,\log p_i$ としても、少し広い倍率で適用すればよい。特に **任意の固定 $\lambda>0$ と $m$ に対して、整数から出発しても、素数から出発しても、個数分布の $m$ の質量はゼロに近づかない。** 極限の存在も値も仮定していない。

## 178.2　証明

第177章を使う。$U=(1+\xi)(m+1)$、$0<\xi<1/4$。二次の係数を $C_2>4$ とする。$H=(1+\beta)L$、$\eta=\min(1,\alpha)/3$。最初の $\eta L$ を $2r$ 等分して奇数番目だけを用いる。それぞれの $a\bmod q$ の位置の箱に平均 $U/r$ を割り当てる。残り全てを一箱として平均をゼロにする。$S$ は前者の総素数数。

第177章の精度を $\delta<\xi/2$ とすれば
$$
 \mathbb E_V S\ge U-\delta,\quad
 \mathbb E_V S^2\le U+2\delta+C_2 U^2,\qquad
 \mathbb P_V(S\ge m+1)\ge
 \frac{(U-\delta-m)^2}{U+2\delta+C_2 U^2}\ge b
$$
である。$b=\xi^2/(20(C_2+2))$ としてよい。余分な素数がある確率は $\delta$ 以下、どれかの奇数番目の箱に二つ以上ある確率は $(C_2 U^2/r+\delta)/2$ 以下。$\delta<b/8$ とし $r=\lceil 8 C_2 U^2/b\rceil$ と取ると確率 $b/2$ 以上で $m+1$ 個以上が別の箱にあり、他に素数がない。

この事象を満たす $q$ の倍数 $n_0$ について、$(n_0,n_0+H]$ の最後の $m+1$ 個の素数の先頭を $p_i$ とする。$\tau=\eta/(4r)$ で (1075) が成り立つ。重みを外すと (1070) で $n_0$ が $\gg X/q$ 個。各 $p_i$ に対し $n_0$ は高々 $1+\eta L/q$ 個であり、異なる先頭は $\gg X/L$ 個ある。最後に $p_i\le n\le p_i+\tau L$ の整数へ出発点をずらす。この間に次の素数がなく、$\eta+\tau<1$ なので $\beta L$ まで同じ $m$ 個を含む。これらの小区間は異なる $p_i$ で交わらない。よって第一の主張も成立する。左向きは最後の $\eta L$ に箱を置き、最初の $m+1$ 個を使う。$\square$

## 178.3　大きさと情報

任意の $\epsilon>0$ について、上の二つの $\gg$ の係数はともに
$$
 \boxed{\quad
 \exp\left\{-C_\epsilon
  \left(1+\log\frac{\varphi(q)}{\min(1,\alpha)}\right)
    \exp\big((4+\epsilon)(m+\beta)\big)\right\}
 \quad} \tag{1076}
$$
以上に取れる。実際、第177.4節で $\epsilon$ を小さく取り直し、$\xi$ も $\epsilon$ に対して小さく取る。$R\le D+U\le 2+\beta+(1+\xi)(m+1)$、$d_{\min}\gg_\epsilon \min(1,\alpha)/(\varphi(q)(m+1)^2)$。$\delta$ は $\epsilon$ だけに依存させられる。(1074) の対数因子、$M$ に掛かる多項式、個数への移行の係数を $\epsilon$ の余裕に吸収する。$X$ の下限は $m,\alpha,\beta,\epsilon$ に依存する。例えば $q\le L^{1-\epsilon'}$、固定 $\epsilon'>0$ でも (1076) の形は $q$ を残して一様に使える。ここで $X$ の下限には $\epsilon'$ も影響する。増大する $q$ に対して $X$ によらない正の割合を主張してはいない。

第176章でも、$u=2\lambda$、$\rho$ を $1/4$ に十分近く取り、$\ell(G)<1/4-\rho$ に変更し、第177.4節の尺度を使えば $c(\lambda)\ge\exp(-C_\epsilon\exp((8+\epsilon)\lambda))$ としてよい。片側だけなら $(4+\epsilon)\lambda$。いずれも巨大な倍率では非常に粗い下界である。

## 178.4　先行結果との範囲の比較

整数からの個数について、Freiberg [*Short intervals with a given number of primes*](https://arxiv.org/abs/1508.00143) は任意の固定 $\lambda,m$ に $x^{1-o(1)}$、Mastrostefano [*Short intervals containing a prescribed number of primes*](https://arxiv.org/abs/1802.10327) は $x/\log x$ の桁、同 [*Positive proportion of short intervals containing a prescribed number of primes*](https://arxiv.org/abs/1812.11784) は $0<\lambda<\epsilon(m)$ で正の割合。Sono [*Bounded intervals containing a given number of primes*](https://arxiv.org/abs/2609.18414v1) Thm 1.1 は長さ $f(x)$ への明示的な上下の条件と明示的下界を与える。本章は $\lambda$ の小ささを要求せず、両方の出発測度を同時に扱う。既存の区間移動の発想を使い、(1075) の内側の間隔を確保して、移動による損失を制御した。Gallagher 型の漸近式や Jha [*The Poisson Tail Conjecture for primes in short intervals*](https://arxiv.org/abs/2605.23014v2) のような条件付き精密分布とは求める結論が異なる。

証明が指定したのは探索する $n$ の総数の下界である。(1075) の $i$ 自身を桁数に関して少ない計算で返すことは示していない。検証用の小標本で (1076) を下回ることは漸近主張への反例ではない。特に (1076) を実測頻度の数値モデルに使わない。


第176章末尾に追記した OpenAI (2026-09-25) の Thm 1.1 は $m=0$ の片側の頻度を既に与える。倍率を少し増せば整数始点にも移せる。一方、正の $m$ の指定には、空ける区間の隣での個数を確保する制御がさらに要る。同稿にも近い重みを使うため、ここでの差は主として結論の範囲・制御の仕方にある。
