# 222　長い二つの観測をずらすときに必要な約数

平方根を超えて第215章の分散の下界をどこまで上げられるか。(1241) には $27/53=0.5094339\ldots$ という限界がある。そこで**分布の良い法を選ぶための約数を、観測同士の誤差を下げる場面でも使う**。この章は素数の分布定理を使わず Weil の Kloosterman 和評価を使う。

## 222.1　約数条件

$\ell(d)=\log d/\log X$、$0<\eta<10^{-4}$ 固定。平方因子のない $e\le X^{.535}$ に台を持つ係数 $\rho'(e)$ を考え
$$
 \ell(e)\ge.5-\eta\quad\Longrightarrow\quad
 \exists\,q\mid e,\quad
 2\max(0,\ell(e)-.5)+10\eta\le\ell(q)\le.135
 \tag{1263}
$$
とする。$q$ は合成数でもよい。$\rho(d)$ も同じ条件。両方とも $X^{o(1)}$ で一様に抑えられるものとする。$B(n)=\sum_{d\mid n}\rho(d)$、$B'$ も同様。

**補題222.** $0<|k|\le X^{\eta/10}$、滑らかな $g$ は正の実軸の固定コンパクト集合に台を持つ。このとき
$$
 \frac1X\sum_n g(n/X) B(n)B'(n+k)
 = \left(\int g\right)
   \sum_{(d,e)\mid k}\frac{\rho(d)\rho'(e)}{[d,e]}
    +O_g(X^{-\eta}).
 \tag{1264}
$$

## 222.2　同じ法の一部を固定して平方する

$d\asymp D,\ e\asymp E$ の二進区間に分け、役を交換してもよいので $D\le E$ とする。交換時は $k$ が $-k$ になり $g$ が平行移動するだけである。$E<X^{.5-\eta}/2$ なら各対の誤差 $O_g(1/X)$ を足して $O(X^{-2\eta+o(1)})$ で済む。端をまたぐ二進区間は $X^{.5-\eta}$ でさらに切る。両側ともこの端以下なら同じ評価。従って $e\ge X^{.5-\eta}$ でよく、区間を切った場合も $d\ll E$。二進区間の長さが縮まっても上界の平均の分母は元の尺度を用いる。

$c=(d,e)\mid k$、$d=c u,\ e=c v$ と置く。$n=d j$ について $j\equiv-(k/c)\bar u\bmod v$。Poisson 公式の 0 周波数は (1264) の主項である。残りは各対で
$$
 \frac1{cuv}\sum_{0<|h|\le H}
   \widehat g\left(\frac{hX}{cuv}\right)
   e_v\left(-\frac{k h}c\bar u\right),
 \qquad H=X^\eta DE/(cX)
 \tag{1265}
$$
となる。$e_v(z)=\exp(2\pi i z/v)$。切断の誤差は全対で任意の冪節約。$H\ge1$ の場合だけを扱うので $\ell(D)\ge.465-\eta$。

$e$ ごとに (1263) の $q$ を一つ選ぶ。$q$ の素因数に $c$ と共通なものがあればその全部を外す。新しい約数も $q$ と書くと $q\mid v$ で、$q\asymp Q$ の二進区間で
$$
 H/Q\ll X^{-8\eta},\qquad Q\le X^{.135}.
$$
$v=r q$ とする。$U=D/c,\ R=E/(cQ)$。$\widehat g(hX/(c u r q))$ は、$u/U$ だけの関数と $h,r,q$ だけの関数の積の和に分けられる。これは $u/U$ の周りに滑らかな切断を掛けた Fourier 展開で、係数の上限は絶対可算和、全体の費用は $O_g(1)$ である。$(u,v)=1$ だけは指数関数の内側に残し、ほかの条件は係数に入れる。

(1265) を足した結果は、$X^{o(1)}/c$ 倍を除いて
$$
 \frac1{U R Q}\sum_{r\asymp R}\sum_{u\asymp U} A_u
    \sum_{q\asymp Q,\ 0<|h|\le H} C_{r,q,h}
    1_{(u,rq)=1} e_{rq}(-(k/c)h\bar u)
$$
の形で、係数の絶対値は 1 以下、$r q$ は平方因子を持たない。$u,r$ に関し Cauchy–Schwarz を使う。上式の絶対値の二乗は、$r$ の平均と $q,h,q',h'$ の和を $Q^2$ で割ったものに、次節の $u$ の規格化した和の絶対値を掛けて足すことで抑えられる。

## 222.3　完備化

$j=(q,q')$、$q=j a,\ q'=j b$ とし、$P=r j a b$、$\Delta=h b-h'a$ とする。$u$ の和は
$$
 \frac1U\sum_{u\asymp U,\ (u,P)=1}
   e_P(-(k/c)\Delta\bar u).
$$
$\Delta=0$ なら $h q'=h'q$ なので組数は $O(QH X^{o(1)})$。この部分の費用は $O(X^{-8\eta+o(1)})$。それ以外は、通常の完備化と Weil の評価で
$$
 \ll X^{o(1)}
  \left(\frac{\sqrt P}{U}+\frac1{\sqrt P}\right)
  |k|^{1/2}(r,\Delta)^{1/2} j^{1/2}(a,h)^{1/2}(b,h')^{1/2}.
$$
実際、Fourier 展開後の各完全和は $\ll \tau(P)\sqrt{P(P,(k/c)\Delta)}$、区間係数の絶対値和は $O(1+\log P)$ である。$P$ の各部分に最大公約数を分け、$(a,b)=1$ を使った。

$(r,\Delta)^{1/2}$ は $q,q',h,h'$ を固定して $r$ で平均すれば $X^{o(1)}$ 以下になる。残りの二つも $h,h'$ で平均すれば同様である。例えば $\sum_{n\le R}(n,f)^{1/2}\le R\tau(|f|)$ を $f\ne0$ に使う。$j$ については
$$
 \sqrt{Pj}\ll\sqrt{EQ/c},\qquad
 \sqrt{j/P}\ll\sqrt{cQ/E}.
$$
従って非対角の費用は
$$
 \ll X^{o(1)}H^2 |k|^{1/2}
 \left(\frac{\sqrt{c E Q}}{D}+\sqrt{\frac{c Q}E}\right)
 \ll X^{-.03}.
$$
実際、第一項では $H^2/D$ を $X^{2\eta}D E^2/X^2$ 以下として $D,E\le X^{.535}$、第二項では $H\le X^{.07+\eta}$ と $E\gg X^{.5-\eta}$ を使えばよい。平方根を戻し、$c\mid k$ と二進区間を足して (1264) が出る。$\square$

この補題で長さ $.535$ は便宜上の値である。外側の法に掛かる係数は $r,q$ の積の関数のまま許した。短い約数をいくつもの積に分解する操作は必要ない。
