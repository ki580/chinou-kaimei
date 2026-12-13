# 106　二進の重みが戻る周期と、素数を除く力

まず 100 章の方法で、大きな法を使うだけで予測力を増せるかを調べる。$X=2^N,\ L=\log X,\ \tau=\log\log L,\ K(n)=n/\varphi(n)$。自然対数を使う。$A>0$ は定数。$1\le t\le N^A,\ M=2^t-1$ とする。

**既知の評価とその補足。**
$$
 \sum_{\substack{p\mid M\\p>(\log N)^B}}\frac1p\ll_A 1/B\quad(B\ge4),\qquad
 \max_{1\le t\le N^A}K(2^t-1)\asymp_A\tau .
 \tag{753}
$$
従って任意の $1\le m\le N^A$ についても $K(mM)\ll_A\tau$。周期の制約だけから来る。最大値の桁は Erdős (1971) の結果の再発見である。[Engberg–Pollack (2021)](https://arxiv.org/abs/2006.02373) 冒頭の (1),(2) と、追加仮説の下での定数に関する Theorem 1.1 を参照。以下には大きい素因数の寄与を分けた短い導出を残す。

$Y=(\log N)^B$。$\operatorname{ord}_p(2)<p^{1/8}$ で $e^v<p\le e^{2v}$ なら、$p$ は $\prod_{h\le e^{v/4}}(2^h-1)$ を割る。この積の対数は $O(e^{v/2})$。従ってこの種の素数の逆数和は $O(e^{-v/2}/v)$。$v=\log Y$ から倍々にして足す。

残りの $p\mid M$ では $\operatorname{ord}_p(2)\mid (p-1,t)$ より
$$
 \tfrac18\log p\ \le\ \log(p-1,t)
   =\sum_{\ell^b\mid t,\ \ell^b\mid p-1}\log\ell .
 \tag{754}
$$
右辺の $\ell$ は素数で $b\ge1$。$d=\ell^b$ が $\sqrt p$ より大きい項を一つでも持つ $p$ は先に除ける。固定した $d>\sqrt Y$ ごとに $p\equiv1\bmod d,\ p<d^2$ の逆数和は整数全体でも $O(\log d/d)$。$\sum_{\ell^b\mid t}1\le\log_2 t$ なので合計は $O_A(\log N\log Y/\sqrt Y)\ll_A 1/B$。

$d\le\sqrt p$ の項は Brun–Titchmarsh の不等式から
$$
 \sum_{\substack{p>Y,\ p\ge d^2\\p\equiv1\bmod d}}\frac1{p\log p}
 \ll \frac1{\varphi(d)\log Y}.
$$
実際、$u\ge\max(Y,d^2)$ のとき $[u,2u]$ にあるこの剰余類の素数は $\ll u/(\varphi(d)\log u)$ 個。二倍区間で足せばよい。一方
$$
 \sum_{\ell^b\mid t}\frac{\log\ell}{\varphi(\ell^b)}
 \ll \sum_{\ell\mid t}\frac{\log\ell}{\ell}
 \ll_A \log\log N .
$$
$\ell\le\log N$ は Mertens の評価、大きいものは $\sum_{\ell\mid t}\log\ell\le\log t$ を使った。(754) を $p\log p$ で割って足せば (753) 前半を得る。

$B=4$ として $p\le Y$ の全てを含めても積は $O(\tau)$。$m$ の側の $p>Y$ の逆数和は $\ll\log m/Y$。下界には $z=(A/2)\log N$ として $t=\operatorname{lcm}(1,\ldots,\lfloor z\rfloor)$ を取る。素数定理から $t=N^{A/2+o(1)}$、かつ全ての $2<p\le z$ が $M$ を割る。これで (753) が従う。$\square$

**使い方。** $N$ 桁の入力を数えているので、$M$ 自身は $N$ の冪よりはるかに大きくできる。それでも、小素数の除外で得る倍率は $O(\log\log N)$。これだけでは、観測した記録が余り以外の情報も含む場合、全記録から得る予測力を制限できない。次章では、どの情報を追加で読んでもこの倍率に留まるかを見つける。
