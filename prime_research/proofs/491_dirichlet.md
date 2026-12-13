# 491　有限の二点和のどこに零点が入るか

## 491.1　余りを固定した Dirichlet 級数

$q$ は固定、$h\bmod q$、$a=(q,h),\ b=q/a$ とする。第484章の内側の和を計算するため、
$$
 \begin{split}
 D_h(z)&=\sum_{n\ge1} K_h(n)n^{-z}
 =\frac{q\,a^{-z}}{\phi(b)}
 \sum_{\chi\bmod b}\overline{\chi}(h/a) F_{q,\chi}(z),\\
 F_{q,\chi}(z)&=\sum_{m\ge1}\frac{S^{(q)}(m)\chi(m)}{m^z}
 =\frac{L(z,\chi)L(z+1,\chi)}{L(2z+2,\chi^2)}\,E_{q,\chi}(z),\\
 E_{q,\chi}(z)&=\prod_p\frac{B_p(z,\chi)}{1+\chi(p)p^{-z-1}},
 \qquad B_p(z,\chi)=
 \begin{cases}
 1 & (p\mid q),\\[1mm]
 \dfrac{p(p-2)+p^{1-z}\chi(p)}{(p-1)^2}&(p\nmid q).
 \end{cases}
 \end{split}\tag{2158}
$$
この章では $\phi(m)=\varphi(m)$、引数を省略すれば $\phi=\phi(q)$。法 1 の指標は常に 1。$\Re z>1$ では $n=am$ として $S^{(q)}(am)=S^{(q)}(m)$、$m\equiv h/a\bmod b$ に指標の直交性を用いる。各局所因子は $(1-\chi(p)p^{-z})^{-1} B_p$。特に $2\nmid q$ で奇数に寄与がない点も式に含まれる。

$E$ は任意の $\delta>0$ について $\Re z\ge-1+\delta$ で絶対収束し有界な正則関数。大きな $p$ で各因子が $1+O_\delta(p^{-2}+p^{-2-\Re z})$ だからである。小さい素数の因子は零になり得る。これは逆向きの証明で確認が必要である。

## 491.2　1 と 0 の近く

$D_h$ の 1 における留数は 1。(2152) からも分かる。0 で
$$
 D_h(z)-\zeta(z)=-\frac{\phi}{2z}1_{h=0}
             +C_h-\frac{\gamma\phi}2\,1_{h=0}+O_q(z), \tag{2159}
$$
と書くと、$\gamma$ は Euler 定数で
$$
 \begin{split}
 C_0&=\frac12+\frac{\phi}2\left(\log\frac q{2\pi}
                  -\sum_{p\mid q}\frac{\log p}{p-1}\right),\\
 C_h&=\frac12-\frac{\phi}{2\phi(b)}\Lambda(b)
  +\frac q{\phi(b)}\sum_{\substack{\chi\bmod b\\\chi\ne\chi_0}}
  \overline\chi(h/a)L(0,\chi)L(1,\chi)
 \prod_{p\mid q}\left(1-\frac{\chi(p)}p\right)
 \prod_{p\nmid q}\left(1-\frac{(1-\chi(p))^2}{(p-1)^2}\right)
 \quad(h\ne0).
 \end{split}\tag{2160}
$$
$\Lambda$ は von Mangoldt 関数。

実際、主指標の $F$ は
$$
 \zeta(z)\zeta(1+z)
 \prod_{p\mid b}(1-p^{-z})
 \prod_{p\mid q}(1-p^{-z-1})
 \prod_{p\nmid q}B_p(z,1)(1-p^{-z-1}).
$$
最後の積の 0 における値は 1、対数微分は各素数で零である。$b=1$ なら $a=q$ で $\zeta(0)=-1/2,\ \zeta'(0)=-(\log 2\pi)/2$ を使う。$b>1$ なら $\prod_{p\mid b}(1-p^{-z})=\Lambda(b)z+O_q(z^2)$。非主指標では $B_p(0,\chi)(1-\chi(p)/p)$ を計算するだけでよい。

## 491.3　密度を一般にした形

$f=f_{ij}$、$k=j-i$、$\widehat f(z)=\int_0^\infty f(x)x^{z-1}dx$ とし
$$
 J_f=\int_0^\infty \left(f(x)-f(0)e^{-x}\right)\frac{dx}x.
$$
$\widehat f(z)=f(0)/z+J_f-\gamma f(0)+O(z)$。また $k$ 個の独立な指数変数の和なので、添字を 1 から $k$ に付け直せば
$$
 \widehat f(z)=\frac{\Gamma(z+k-1)}{\prod_{l=1}^k t_l}
 \int_{\substack{u_1,\ldots,u_{k-1}\ge0\\ \sum_{l<k}u_l\le1}}
 \left(\sum_{l=1}^k\frac{u_l}{t_l}\right)^{-z-k+1}d\mathbf u,
 \qquad u_k=1-\sum_{l<k}u_l. \tag{2161}
$$
$k=1$ の積分は一点での値とする。畳み込みを $x_l=x u_l$ に変数変換した式で、縦方向の指数減衰も直ちに得る。

これより
$$
 \boxed{\ 
 \sum_{m\ge1}(K_h(m)-1)f(m/L)
 = f(0) C_h-\frac\phi2\,1_{h=0}\big(f(0)\log L+J_f\big)
       +O_{\varepsilon,q}(L^{-\eta+\varepsilon}).\ } \tag{2162}
$$
無条件に $\eta=1/2$。法 $q$ の全ての約数の指標 $\chi$ について、$\chi^2$ を誘導する原始指標の一般リーマン予想を仮定すれば $\eta=3/4$。法 1 も含めリーマン予想が必要な場合がある。

証明する。Mellin 逆変換で $(D_h(z)-\zeta(z))\widehat f(z)L^z$ を $\Re z=2$ で積分し、$\Re z=-\eta+\varepsilon$ に移す。通過する極は 0 だけで、(2159) からその留数が (2162) の表示部分である。誤差については、分母の逆数を除き固定した帯で高々多項式増大である。$\eta=1/2$ なら分母の逆数は絶対収束の範囲。$\eta=3/4$ の場合は高さ $|y|\ge4$ で $2+iy$ を中心に半径 $3/2-\varepsilon$ の円内に $\log L(s,\chi^2)$ の正則な枝を取る。中心で有界な枝とし、実部の上限 $O_{q,\varepsilon}(\log(2+|y|))$ と Borel–Carathéodory の定理により、半径 $3/2-2\varepsilon$ で絶対値も同じ上限。従って $1/L$ は多項式増大で十分である。小さい高さでの主指標の極は逆数にとって零。これと (2161) で移動が正当化される。$\square$
