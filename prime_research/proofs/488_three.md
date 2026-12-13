# 488　三つの周波数が同時に小さくなる費用

**補題488。** (2148) の $W_3$ は任意の $\varepsilon>0$ に対し $O_\varepsilon(L^{-2+\varepsilon})$。

[Thomas F. Bloom, Vivian Kuperberg, Odd moments and adding fractions](https://arxiv.org/abs/2312.09021) や [Vivian Kuperberg, Odd moments in the distribution of primes](https://arxiv.org/abs/2109.03767) の問題と同じく、独立な分数の集合の加法的制限を使う。ここでは順序の付いた三つの位置に指数減衰の重みがある。二つの間隔を別々に和にできる場合の直接の証明を記す。

## 488.1　分母の積を先に切る

(2149) で両方の間隔を別々に $1\le h,l\le H=\lceil C_1 Lv\rceil$ にしてよい。外は任意の負冪の誤差になるよう $C_1$ を選ぶ。位置は $0,h,h+l$。行列の積を成分に分け、$Z_i$ の任意の一成分について議論する。$W_i^{(p)}=1_{i\not\equiv b_p}/(1-1/p)-1$、$b_p$ は消去余りとする。その成分は
$$
 M(U+i)\prod_{\substack{p\le P\\p\nmid q}}(1+W_i^{(p)})
        -\frac1q\sum_{a\bmod q}M(a),
 \qquad M(a)=\frac q\phi 1_{a\in U_q}(A_a)_{\rm 成分}.
$$
$M$ は固定周期関数である。各 $p$ がどの位置に $W^{(p)}$ を供給するかで展開する。一つだけの位置に供給する項は平均零。従って使う素数は二点または三点に作用する。どの素数も作用しない位置では $M$ の平均を引く。それ以外の位置には $M$ がそのまま残る。

作用する素数の積を $Q$ とする。$Q>L^{20}$ を捨てた誤差は各 $h,l$ について $O_\varepsilon(L^{-10+\varepsilon})$ である。実際、二点または三点の $W^{(p)}$ の積の**平均を取った後**、その絶対値は $p\mid h l(h+l)$ なら $O(1/p)$、それ以外なら $O(1/p^2)$。例外余りでは値 $-1$、通常は $1/(p-1)$ だからである。各項に $Q^{1/2}$ を掛けた後の全絶対和は
$$
 \ll \prod_{p\mid h l(h+l)}(1+C/\sqrt p)
      \prod_p(1+C/p^{3/2})\ll_\varepsilon L^\varepsilon.
$$
$M$ の平均を引く有無で定数が変わるだけである。この打切りを、個々の周波数を絶対値で抑える前に行う。

## 488.2　三つの非零周波数

$e(x)=\exp(2\pi i x)$ とする。各 $W_i^{(p)}$ は
$$
 -\frac1{p-1}\sum_{u=1}^{p-1}e(u(i-b_p)/p).
$$
従って $b_p$ について平均すると、その素数に関係する周波数の和が $0\bmod 1$ である必要がある。$M$ の周波数も $U$ による平均で同様。第 1、2 位置だけに関係する素数の積を $a$、第 2、3 を $b$、第 1、3 を $c$、三つ全てに関係するものを $d$ とする。これらは互いに素、$abcd=Q$ で $q$ とも互いに素。

位置ごとの総周波数を $\alpha,\beta,\gamma$ とする。$\alpha+\beta+\gamma=0\bmod 1$ で、全てが非零である。実際に関係する素数があればその成分が非零で、なければ $M$ の平均を除去している。これら三つの総周波数を決めると、中国剰余定理により全ての局所周波数が決まる。係数の絶対値は
$$
 \ll_{\varepsilon,q}\frac{L^\varepsilon}{a^2 b^2 c^2 d^3}.
$$
$\prod_{p\mid Q}(1-1/p)^{-3}$ を吸収した。ここで
$$
 \alpha=\frac{u}{qacd},\qquad \gamma=\frac{w}{qbcd}
       \qquad\bmod1,\qquad
 0<|u|\le qacd/2,\quad 0<|w|\le qbcd/2
$$
と代表を取る。$\beta$ の分母は $qabd$ を割るので
$$
 \boxed{\qquad c\mid bu+aw,\qquad bu+aw\ne0.\qquad} \tag{2150}
$$
等号で零になると $\beta=0\bmod1$ となってしまう。これが三次で平方根分を節約する箇所である。

## 488.3　和を取る

周波数の因子は $e(-\alpha h+\gamma l)$。残る $h,l$ 依存は (2148) の $B_*^{h-1},B_*^{l-1}$ の成分だけ。幾何和と (2149) の部分和分で二重和は
$$
 \ll_q\frac{acd\cdot bcd}{|u w|}.
$$
係数と掛けて足すと、$\ell^{-2}$ を除いて
$$
 \ll_{\varepsilon,q} L^\varepsilon
 \sum_{a,b,d\le L^{20}}\;
 \sum_{\substack{0<|u|,|w|\le qL^{20}\\bu+aw\ne0}}
 \frac{\tau(|bu+aw|)}{a b d |u w|}
 \ll_{\varepsilon,q} L^{O(\varepsilon)}.
$$
(2150) で $c$ の可能性を約数の個数 $\tau$ で抑えた。引数は $L$ の固定冪以下なので任意の小さい正冪で足りる。初めから $\varepsilon$ を小さく取れば補題を得る。$\square$
