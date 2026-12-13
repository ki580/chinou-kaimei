# 223　算術級数での平均誤差を、短い窓の分散に変える

本章の結果は**入力を明記した含意**である。特に一様性に気を付ける。固定した一つの整数 $a$ についての $O_a$ から、$|a|\le(\log X)^C$ に対する一様な結論を推論しない。

## 223.1　法の集合

$L=\log X$、$C>0$ を固定する。法の集合 $\mathcal D_X$ が、任意の $A>0,\ D>1$ に対し
$$
 \sup_{0<|k|\le L^C}\ \sup_{X/D\le Y\le DX}
 \sum_{\substack{d\in\mathcal D_X\\(d,k)=1}}
 \left|\pi(Y;d,-k)-\frac{\pi(Y)}{\varphi(d)}\right|
 \ll_{A,C,D} XL^{-A}
 \tag{1266}
$$
を満たすとする。各 $C$ で用いる集合が異なってもよい。$Z\le X^{.535}$、$0<\eta<10^{-4}$ 固定。第214章と同様の $m$ を用いる。ただし (1234) では $a\le X^{.46}$ とする。$m$ は実数、$m(r)\ne0$ なら $r>X^\eta$ とし、$d\mid r$ かつ $d\ge X^{.5-\eta}$ なら $d\in\mathcal D_X$ かつ $d$ に (1263) の約数があるとする。
$$
 J_X(m)=\frac1L\sum_{r\le Z}^{\flat}
         \frac{2m(r)-m(r)^2}{\varphi(r)} .
$$

**命題223.** $J_X(m)\ge0$ とすれば (1240) が $H\le L^C$ で成り立つ。素数指示と $\Lambda$ にも同じ変更で使える。(1266) が各 $C$ で使え、$J_X(m)\ge j-o(1)$ なら、$1\le X/T\le(\log T)^D$ の任意の固定 $D>0$ に対し、(1254) は $F_T^*(\alpha)\ge j-o(1)$ を満たす。

**証明.** (1235) の証明で $K\ge X^{.005}$ に変え、大きな $b$ の長さの下限を $X^{.004}$ とすれば同じ証明でよい。異なる位置では補題222を使う。$\theta$ との積では (1266) と部分和分により (1243) の右辺を任意の $L^{-A}$ に変えられる。詳しくは、$d<X^{.5-\eta}$ を Bombieri–Vinogradov で補い、誤差 $e_d$ の絶対値を $O(X L^2/d)$ で抑えて
$$
 \sum_d |\rho_m(d)e_d|
 \le\left(\sum_d |e_d|\right)^{1/2}
     \left(\sum_d |\rho_m(d)|^2 |e_d|\right)^{1/2}
 \ll \left(\sum_d |e_d|\right)^{1/2}
        (XL^{O(1)})^{1/2}
$$
とする。第215章の射影で残す導手は 1 だけなので、主項は $O(X^{-\eta+o(1)})$ の大きさである。$m$ の係数の上限は $\tau(r)^{O(1)}$。残りは第215.3節と同じである。

第218章の重みを使う場合、$|k|\le (X/T)L^2$ の範囲には $C>D+3$ を使う。変換の引数が増えても、固定階の微分は対数の固定冪以内である。残りの範囲は、試す側の台から $y$ も $\asymp X$ なら $(1+T|k|/X)^{-A}$、$y$ がこの範囲を外れる十分遠い部分は $T^{-A}$ で抑える。前者では $\theta,\Lambda,B$ それぞれの二乗平均を $L^{O(1)}$ で抑え Cauchy–Schwarz を使う。後者は $f$ の両端での減衰で (1256) の級数の絶対値和が $O(\sqrt{X}L)$ となることを使う。従って $A$ を十分大きく選べば (1257) が残り、同じ平方完成ができる。$\square$

## 223.2　約数を含む周波数の選択

$0<\omega\le .035$、連続関数 $U:(0,\omega)\to(0,.1]$ に対し $2\delta<U(\delta)$ とする。任意の固定した $0<\delta<\omega$ と $2\delta<a<b<U(\delta)$ に対し
$$
 \mathcal D_X(\delta,a,b)=
 \left\{d\le X^{.5+\delta}:
    \exists p\mid d,\quad X^a<p\le X^b
 \right\}
 \tag{1267}
$$
に (1266) が使えるとする。$p$ は素数である。

**定理223.** このとき命題223の結論で
$$
 \boxed{\quad j=\frac12+
 \int_0^\omega \left(1-\frac{1}{1+\lambda+\lambda^2/2+\lambda^3/6}\right)
 d\delta,\qquad \lambda=\log\frac{U(\delta)}{2\delta} .\quad}
 \tag{1268}
$$
厳密には各固定 $\epsilon>0$ に対し $j-\epsilon$ を実現する $m$ を作れるので、結論の下界は $j-o(1)$ でよい。

**証明.** $X^\eta<r<X^{.5-\eta}$ で $m=1$、上の側を有限個の互いに素な帯 $X^{.5+\gamma}<r\le X^{.5+\delta}$、$0\le\gamma<\delta<\omega$ に分ける。各帯で $a,b$ を (1267) のように取り、$N(r)=\#\{p\mid r:X^a<p\le X^b\}$、$\nu=\log(b/a)$ とする。$\eta$ は全ての選択の後で十分小さくする。$m=P(N)$、$P$ は $P(0)=0$ の三次以下の多項式とする。帯以外でまだ定義していない $m$ は 0。$d\mid r$ かつ $d\ge X^{.5-\eta}$ なら $r/d\le X^{\delta+\eta}<X^a$。数えた $p$ は全て $d$ にも残る。これで (1263),(1267) を満たす。$P(N)$ は高々三つの素数の積が $r$ を割る指示関数の線形結合なので (1234) の $a$ に相当する積は $X^{.3}$ 以下である。

この帯で測度 $1/((\delta-\gamma)L\varphi(r))$ の平方因子なしの $r$ にわたる和を $\mathcal E$ とする。$Z_\nu$ を平均 $\nu$ の Poisson 変数として
$$
 \mathcal E\binom{N}{i} =
 \mathbb E\binom{Z_\nu}{i}+o(1)=\frac{\nu^i}{i!}+o(1)
 \quad(0\le i\le5)
 \tag{1269}
$$
となり、$i=6$ では左辺が右辺以下である。実際、$i$ 個の異なる $p$ の積 $D$ を固定する。$r=Dv$ で $(v,D)=1$ を外す費用は $v$ の $1/\varphi(v)$ 和で $O_i(L X^{-a})$ にできる。$\ell(D)\le5b<.5$ なら帯での $v$ の和は $(\delta-\gamma)L+O(1)$、それ以外でもこの値を上回らない。あとは $1/\varphi(D)$ を足し Mertens の逆数和を使う。$2P-P^2$ の第六次係数は非正なので、$\mathcal E(2P(N)-P(N)^2)$ は Poisson 平均を $o(1)$ より大きく下回らない。

残る計算は三次までの Charlier 多項式による最小二乗である。
$$
 C_i(n)=[z^i](1+z)^n e^{-\nu z},\quad
 D_3(\nu)=\sum_{i=0}^3\nu^i/i!,\quad
 1-P(n)=D_3(\nu)^{-1}\sum_{i=0}^3(-1)^i C_i(n).
 \tag{1270}
$$
$C_i(0)=(-1)^i\nu^i/i!$ なので $P(0)=0$。生成関数二つの積の期待値は $e^{\nu zw}$ であり、$\mathbb E C_i(Z_\nu)C_j(Z_\nu)=1_{i=j}\nu^i/i!$。従って $\mathbb E(1-P(Z_\nu))^2=1/D_3(\nu)$。Cauchy–Schwarz で $1-P(0)=1$ を満たす中で最小と分かる。これで帯当たり $(\delta-\gamma)(1-1/D_3(\nu))$ の寄与が得られた。$a,b$ を端に近付け、帯を細かくし、$\eta$ を小さくすれば (1268) が従う。両端は被積分関数の上限 1 を使って捨ててよい。$\square$

選択した帯の外で素数の情報を失う。帯の内側でも、印を一つも持たない法と、三次で補間し切れない分の損失が残る。計算では、観測の法をすべて作れば $X$ の固定正冪を要する。この結果は素数の位置を安く計算するアルゴリズムを与えるものではない。


## 223.3　一様性の点検を分ける

$\omega=1/(2(s+2)),\ U(\delta)=\min(.1-1.4\delta,.5-s\delta)$ と置く。

* $s=19$ では James Maynard, [Primes in arithmetic progressions to large moduli I](https://arxiv.org/abs/2006.06572v2), Theorem 1.1, Corollary 1.2 の法の範囲に当たる。
* $s=17$ では [arXiv:2611.29075v2](https://arxiv.org/abs/2611.29075v2), Theorem 1.1(I) に当たる。$p\sim P$ のとき、同論文の $Q_2=2P,\ Q_1=X^{.5+\delta}/P$ である。条件 (7) の左辺の指数は順に $1+2\delta-\ell(P),\ 3.5+7\delta+5\ell(P),\ 8.5+17\delta+\ell(P)$ に $O(1/L)$ を加えたもの。二進分割による損失は $O(L)$。$Y$ が $X$ の固定倍率の範囲にあることも余裕で吸収される。

これらの**定理の文面**は固定した剰余に対するもので、(1266) では $k$ が増えてよい。従ってここではその一様化を仮定した数値として扱う。$s=19$ の場合でも Walker の $27/53$ を超える。Walker の仮定と一様化は別の条件である。

| $s$ | (1268) の厳密な下界 |
|---|---|
| 19 | .51601614 |
| 17 | .51666655 |

[src11/multiplier.py](../src11/multiplier.py) と [checks/multiplier.json](../checks/multiplier.json) を参照。被積分関数は単調減少なので五万等分の右端の和を使う。対数の引数を $2^j$ 倍と $[1,2)$ の部分に分け、第217章の級数の正の項を50項だけ足し、各除算で $10^{-20}$ の単位で切り下げた。$1-1/D_3$ は非負の引数で増加する。丸めた数の最終桁を再び切り下げている。
