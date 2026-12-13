# 244　二つの長さが近いとき、大きい素因数を使う

第242章の上限 $(4-7\xi)/5$ を課すのは第237章の 3 だけである。法に関する係数の形を利用してこの制限を緩める。Li, [arXiv:2611.29075v2](https://arxiv.org/abs/2611.29075v2) §§4–6 の分散法である。ここでは原始導手への射影で、平均の主要項を出す計算を簡単にする。

## 244.1　補題

$P=X^b,\ T=R_0P,\ N=X^v,\ MN\asymp X$ とし
$$
 .499\le\ell(T)\le .527,\qquad .06\le b\le .13,\qquad
 .473\le v\le .5 .
$$
次の $(r_0,p)$ は平方因子のない積、$p$ は素数、$(r_0 p,a)=1$ に限る。$1\le |a|\le X^\sigma$、$\sigma>0$ は十分小さい。$\prec1$ の任意の係数に対し
$$
 \sum_{r_0\asymp R_0,\ p\asymp P}\lambda_{r_0}\nu_p
 \sum_{m\asymp M,\ n\asymp N}\alpha_m\beta_n D_{r_0p,a}(mn)
 \ll X^{1-c}
 \quad(c>0)
 \tag{1349}
$$
が成り立つ。$D$ は (1290) である。$N\le X^{.5+o(1)}$ や端点での固定倍率にも同じ証明が使える。

## 244.2　分散の導入

$E=X^\eta,\ 0<\sigma\ll\eta\ll.001$ とし、$e\sim E$ を素数とする。$e\nmid r_0 n$ を課し $e$ で平均すれば誤差は $\prec X/E$ である。実際、各項に対する除外率は $\prec 1/E$、各 $mn$ で第230.1節により絶対値の和は $\prec1$。この後は $e$ を一つ固定する。$p$ に用いる素数と $r_0$ に用いる素数を二色に分ける。第234.4節同様に彩色の期待値を取ればよく、係数 $2^{\omega(r_0)+1}$ も分離できる。

(1290) で $r_0=j r$ の部分を開き $\mu(j)1_{(mn,j)=1}/\varphi(j)$ を外に出す。$j$ ごとに残るのは $\Delta_r(mn) D_{p,a}(mn)$ で、$r\asymp R=R_0/j$。$j$ による単元条件は個別の係数に入れる。$RP<X^{1/2-\sigma}$ には第234.1節の大篩が使える。実際、指標に展開すると導手は $p$ の倍数である。$t=rp$、導手 $u$ として、$t/u$ を固定すればその逆オイラー関数が外に出る。$t$ ごとに $p$ の選び方は $\prec1$、指標の絶対値和で上から抑えられる。以下では
$$
 RP\ge X^{.5-\sigma},\qquad X^{.37-\sigma}\le R\le X^{.467}\ll N/E .
$$
係数 $\lambda_{jr}$ を $\lambda'_r$ と書く。$r,m$ と $n\bmod e$ で Cauchy–Schwarz を使う。滑らかな非負の上界 $w(m/M)$ を取り、
$$
 \sum_{r}\sum_{z\bmod e}^{*}\sum_m w(m/M)
 \left|\sum_{n\equiv z\bmod e}\beta_n\Delta_r(mn)
                   \sum_p\nu_p D_{p,a}(mn)\right|^2
 \ll \frac{MN^2}{RE}X^{-c_1}
 \tag{1350}
$$
を示せばよい。$r$ は元の支えに限る。開くと $(n_1n_2,re)=1,\ n_1\equiv n_2\bmod re$。

### 例外項

$m n\asymp X$ で $\sum_p|D_{p,a}(mn)|\prec1$。また
$\sum_{r,m,n_1}\Delta_r(mn_1)\ll MN$ である。$m$ が一つの剰余類に入り $R\ll M$ だからである。$n_2=n_1$、$g=(n_1,n_2)>X^\sigma$、$p_1=p_2$ を除く費用は (1350) の $MN^2/(RE)$ で規格化すると
$$
 \prec ER/N+X^{-\sigma}+1/P.
$$
実際 $n_2\ne n_1$ では $n_2-n_1$ は $g r e$ の非零倍数で、$g\mid n_1$。また同一の $p$ では $r,m,n_1,p$ を固定したとき $\sum_{n_2\equiv n_1\bmod re}|D_{p,a}(m n_2)|\ll N/(REP)+1$ である。

$D_{p,a}$ を $\Delta_p-1/p$ にしてよい。$p$ に関する誤差の絶対値和は各 $mn$ で $\prec1/P$。$m$ に Poisson 変換すると定数項は $p_1\nmid n_1,\ p_2\nmid n_2$ なら中国剰余定理で消える。いずれかが割り切るときも $p_i$ の一つは約数に限られ、周期平均の絶対値は $\ll 1/(R P^2)$ なので同じ $1/P$ の節約を得る。二つの $-1/p_i$ の積には周期 $r$ しかなく、非零周波数は任意の冪だけ小さい。

## 244.3　片方だけに合同がある項

$\Delta_p$ と $-1/p'$ の場合には $p'\ne p$ の和を取って係数に含められる。$n_2=n_1+k re,\ 0<|k|\ll N/(RE)$。$r,k$ を固定すると、非零周波数の残りには $M/(RP)$ が掛かり、$n_1$ に対する $\prec1$ の重みと
$$
 \sum_{p,\ 0<|h|\le H_1,\ (n_1,rp)=1}
      c_{p,h,r} e_{rp}(a h\overline{n_1}),\quad
 H_1=X^\sigma RP/M,\qquad c_{p,h,r}\prec 1
$$
が現れる。Poisson 変換の外側の裾は重みの急減少により無視する。$H_1<1$ なら空。$n_1$ の Cauchy–Schwarz により、上の和の二乗を滑らかに $n_1\asymp N$ で平均し、さらに $r$ で平均したものが $P^2$ より固定冪だけ小さければよい。$n_2$ の範囲や $g$ の条件等は平方の外側で消える。

開いた二組の合成法は $r[p,\widetilde p]$、分子は
$A=a(h\widetilde p-\widetilde h p)/(p,\widetilde p)$。$H_1\ll P X^{-.03}$ なので $A=0$ は同じ組に限られる。残りは (1335) により規格化後、対角を含め
$$
 \prec H_1/P+H_1^2(\sqrt R\,P/N+1/R).
$$
$A\ne0$ を固定して $r$ について $(A,r)/r$ を平均した。第二項の指数は $x=\ell(RP)$ として $2.5x+.5b+v-2+2\sigma<-.11$、第三項の指数も $x+b+2v-2+2\sigma<-.34$ である。$\Delta_p$ の側を交換した場合にも同じ評価が使える。

残る二つの合同の積に対する証明を次章で行う。
