# 507　幅ごとの誤差の二乗平均から零点の最右端を測る

## 507.1　特異級数だけの定理

$q$ は固定。第505章 (2202) を実数 $y>0$ に延長して
$$
 \begin{split}
 C_q(y)&=2\sum_{1\le n\le y}(y-n)S^{(q)}(n)-y^2,\\
 G_q&=\gamma+\log(2\pi)+\sum_{p\mid q}\log(p)/(p-1),\qquad b=\phi(q)/q,\\
 E_q(y)&=C_q(y)+b y(\log y+G_q-1),\\
 U_q(Y)&=\left(Y^{-1}\sum_{Y<h\le 2Y}E_q(h)^2\right)^{1/2}.
 \end{split}\tag{2210}
$$
この章の $E_q$ は (2158) の Euler 積とは別の量である。法 1 では Goldston–Suriajaya の $E(y)$ の 2 倍。$\Theta$ をゼータの非自明零点の実部の上限とする。$1/2\le\Theta\le1$。

**定理案507（無条件）。** $\varepsilon>0$ について
$$
 U_q(Y)\ll_{q,\varepsilon}Y^{\Theta/2+\varepsilon}.
 \quad 5\mid q\ \Longrightarrow\
 \left(U_q(Y)\ll_{q,\varepsilon}Y^{1/4+\varepsilon}
 \ \text{が任意の }\varepsilon>0\text{ で成立}\ \iff\ \mathrm{RH}\right).
 \tag{2211}
$$
$5\mid q$ かつ $\Theta\le2/3$ なら $\limsup \log U_q(Y)/\log Y=\Theta/2$。二乗平均の代わりに、一乗の絶対値の平均でも同じ。幅を固定した剰余類のみに間引いてもよい（$Y$ でなく標本数で割る）。残る範囲については次章で観測を追加する。

## 507.2　連続と離散

まず $\sum_{n\le y} S^{(q)}(n)=y+O_q(\log(2y))$ を用いる。実際、$e=2$ を $2\nmid q$ のとき、$e=1$ を $2\mid q$ のときとし、
$$
 S^{(q)}(n)= e\prod_{p\nmid 2q}(1-1/(p-1)^2)
   \ 1_{e\mid n}
   \sum_{\substack{d\mid n\\(d,2q)=1}}\mu_{\rm M}^2(d)\prod_{p\mid d}(p-2)^{-1}.
$$
$d\le y$ の重みの和は $\prod_{2<p\le y}(1+1/(p-2))\ll\log(2y)$、$1/d$ を付けたときの $d>y$ は部分和から $O(\log(2y)/y)$。主項は Euler 積で相殺する。よって $E_q$ は連続で、各整数の間で微分が $O_q(\log(2y))$ に抑えられる。$y\ge1$ の固定幅の移動により $E_q(y)$ の変化は対数程度。区間 $[Y,2Y]$ での連続の $L^1,L^2$ 平均から離散へも逆へも、固定個の隣の二倍区間を使い対数程度を加えれば移せる。

## 507.3　二乗可積分性

$F(z)=F_{q,1}(z)$ を (2158) の法 1 の指標に対応するものとする。$\Re z>1$ で
$$
 \mathcal I(z)=\int_1^\infty E_q(y)y^{-z-2}\,dy
 =\frac{2F(z)}{z(z+1)}-\frac1{z-1}
       +b\left(\frac1{z^2}+\frac{G_q-1}{z}\right). \tag{2212}
$$
(2159) または Euler 積から $F$ の 1 の留数は 1、0 で $F(z)=-b(1/z+G_q)/2+O_q(z)$。従って右辺は $1,0$ で正則。$\Re z>\Theta/2-1$ の全域で正則である。

$\sigma=\Theta/2-1+\delta,\ 0<\delta<1/16$ とする。$T=2+|\Im z|$。$\sigma\le\Re z\le2$ で高さが大きいとき $1/\zeta(2z+2)\ll_{\eta,\delta}T^\eta$ を任意の $\eta>0$ で使える。同様に $\zeta(s)\ll T^\eta$ は $\Re s\ge\Theta+\delta$ の固定帯で成り立つ。実際、中心 $2+it$ で対数の枝を取り、半径 $2-\Theta-\delta/2$ までは Borel–Carathéodory により $|\log\zeta|\ll_\delta\log T$、半径 $1/2$ では $O(1)$。三円定理で半径 $2-\Theta-\delta$ までは $O_\delta((\log T)^{1-c_\delta})$。右側の絶対収束域は直接評価する。

線 $\Re z=\sigma$ で $\zeta(z)\ll_\delta T^{3/2-\Theta/2-\delta}$。$\Theta<2/3$ なら $\delta$ をさらに小さくして $1-\Theta/2-\delta>\Theta$ とでき、機能等式から $\zeta(1+z)\ll_{\eta,\delta}T^{1/2-\Theta/2-\delta+\eta}$。よって分子の二つの積は $\ll T^{2-\Theta-2\delta+\eta}$。$\Theta\ge2/3$ なら通常の凸性評価 $\zeta(1+z)\ll_{\eta,\delta}T^{1/2-\Theta/4-\delta/2+\eta}$ を使い、積は $\ll T^{2-3\Theta/4-3\delta/2+\eta}$。両方とも $\eta$ を小さくすれば逆数を掛けても指数が $3/2$ より真に小さい。Euler 積 $E_{q,1}$ は有界。従って $\mathcal I(\sigma+it)$ は $t$ で二乗可積分である。これは絶対可積分性を要求するよりも弱い。

Mellin の Plancherel から
$$
 \int_1^\infty |E_q(y)|^2 y^{-2(1+\sigma)}\,\frac{dy}{y}<\infty.
 \tag{2213}
$$
詳しくは $u=\log y$ とし、$\Re z=2$ 上で (2212) は $1_{u>0} E_q(e^u)e^{-3u}$ の Fourier 変換である。$C^\infty$ のコンパクト台の試験関数を用いて逆変換し、$e^{(2-\sigma)u}$ を掛ける。右辺は帯内で高々多項式増大、試験関数の変換は急減少なので積分線を $\sigma$ に移せる。こうして $1_{u>0} E_q(e^u)e^{-(1+\sigma)u}$ が $\mathcal I(\sigma+it)$ の逆変換と分布として一致する。これで (2213) が正当化された。二倍区間ごとに使って (2211) の上限を得る。

## 507.4　逆向き

$5\mid q$ とする。$\Theta>1/2$ なら任意の $\lambda\in[1/2,\Theta)$ について、実部が $\lambda$ を越える正の高さの零点のうち最も低い $\rho$ を選びたい。ここで**単に最も低いものでは不十分な場合がある**。$\zeta(\rho/2)=0$ なら $1-\overline\rho/2$ が高さが半分で実部 $>1/2$ の零点になるが、実部が $\lambda$ を越えるとは限らない。従ってこの論法だけで $\Theta/2$ までの下限は示せない。

実際に残る極の範囲を調べる。$\Theta_q^*$ を、$\Re z\ge-3/4$ にある $2F(z)/(z(z+1))$ の**非実の極**についての $2(1+\Re z)$ の上限とする。$5\mid q$ なら第493.3節と同じ最小高さの論法を $\lambda=1/2$ に適用して
$$
 \tfrac12\le\Theta_q^*\le\Theta,\qquad
 \Theta_q^*=\tfrac12\ \Longleftrightarrow\ \Theta=\tfrac12 .
 \tag{2214}
$$
$\Theta\le2/3$ なら、実部 $\beta$ が上限に近いときの $1-\beta/2$ を考えると、$\Theta<2/3$ ではそもそも分子に零点を作れない。$\Theta=2/3$ では $\beta<2/3$ なら同様で、$\beta=2/3$ の零点があれば、その直線上で最も低いものを使えばよい。従ってこの範囲では $\Theta_q^*=\Theta$。

一乗平均が $O(Y^\alpha)$ なら、連続版に戻し (2212) 左辺の積分を二倍区間に分けて $\Re z>\max(0,\alpha)-1$ で正則となる。従って両平均の指数は $\Theta_q^*/2$ 以上である。$\Theta>2/3$ の場合に上限と下限を一致させるには別の工夫が要る。次章で分子の相殺を取り除く。
