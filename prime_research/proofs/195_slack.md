# 195　余った台も使い切らないと、係数 1 には届かない

消去の向きに限ると、第193章の二重指数の分母にあった $1+R/\rho$ も消せる。これは二乗にする前の振幅自身との内積を取ることで得られる。

## 195.1　出発点

第192章の一箱版で下端 $Y$ を任意の $L^{100}\le T\le X$ とする。$t=\log T/L,\ \beta=K_T/L,\ D=\beta N$。$E=\mathscr E(F)$。$x_+=\max(x,0)$ と書く。

**補題195.** 絶対定数 $C$ を使い
$$
 \boxed{\quad
 (\sqrt D-\sqrt M)_+^2
 \le E\left\{\log\left(1+\frac{\rho-E}{t}\right)+C\right\}.
 \quad}\tag{1143}
$$
従って
$$
 (\sqrt D-\sqrt M)_+^2\le
 \rho\,[\log(1+\rho/t)-\log\log(e+\rho/t)+C'] .
 \tag{1144}
$$
台の制限の限界まで各成分を使うと、内積の相手に新たな素因数を付ける余地がない。その事情が (1143) の $\rho-E$ である。

**証明。** まず、$0\le b\le1$ で
$$
 K_T\sum_{1<d\le X^b}\frac1{\varphi(d)\log d}
 \le\log(1+b/t)+C_1 \tag{1145}
$$
である。和は平方因子がなく全素因数が $T$ より大きいものに限る。$b<t$ では和が空、他では第192.3節で上限 $X$ を $X^b$ としてそのまま示せる。

第192.2節の分解を使い、$F_{s,d}$ のうち $B_{p,s}$ の因子を持つ素数の積が $a$ の成分を $F_{s,d}[a]$ と書く。$ad\le X^\rho,\ (a,d)=1$ が必要。$F_{s,1}[a]$ は $F[a]$ の直交射影である。(1132) と Cauchy–Schwarz により
$$
\begin{aligned}
 D-\sqrt{DM}
 &\le\beta\sum_s (1-\Re\langle F,\widetilde F_s\rangle)\\
 &\le\beta\sum_s\sum_{d>1}\|F_{s,d}\|^2
 +\beta\sum_{s,a,d>1}^{*}
     \frac{|\langle F_{s,1}[a],F_{s,d}[a]\rangle|}{\sqrt{\varphi(d)}} .
\end{aligned}
$$
最後の記号は全 $s,\ a\ge1,\ d>1,\ ad\le X^\rho$ を表す。第一和は (1134) と $\beta/t\ll1$ により $O(E)$。第二和の二乗は
$$
 \le(1+O(1/T))E\cdot\beta^2
   \sum_{s,a}\|F_{s,1}[a]\|^2
   \sum_{1<d\le X^{\rho-(\log a)/L}}
                    \frac L{\varphi(d)\log d}.
$$
ここで費用 $\log d/L$ を $F_{s,d}[a]$ の側に掛けた。(1145) と射影の縮小性、$\log$ の凹性を順に使うと、この上界は
$$
 \le D E\left\{\sum_a\|F[a]\|^2
     \log\left(1+\frac{\rho-(\log a)/L}{t}\right)+O(1)\right\}
 \le D E\left\{\log(1+(\rho-E)/t)+O(1)\right\}.
$$
$D>0$ で $\sqrt D$ で割る。$u=(\sqrt D-\sqrt M)_+$ とすると $u\le A+O(E/\sqrt D)$ の形であり、$u\le\sqrt D$ より $u^2\le A^2+O(E)$。これで (1143)。

(1144) では $H=\rho/t,\ y=1-E/\rho$ と置く。$H$ が有界なら明らか。$H$ が大きければ
$$
 (1-y)\log(1+Hy)=
 \log H-y\log H+\log(y+1/H)-y\log(y+1/H).
$$
最後の項は上に有界、中央の二項は $\log z-z\le-1$ を $z=(y+1/H)\log H$ に適用して $-\log\log H+O(1)$ 以下である。$\square$

## 195.2　情報量と質量の制限の改良

第193章の下端 $Y$ から始める。$R_-=(\sqrt D-\sqrt M)_+^2$。途中までの各剰余で (1144) を使い $Q$ で平均すると、$(\sqrt x-\sqrt y)_+^2$ の同時凸性により (1137) の代わりに
$$
 (\sqrt{D(T)}-\sqrt M)_+^2
 \le\rho[\log(1+\rho/t)-\log\log(e+\rho/t)+C'] .
$$
凸性は $\sup_{0\le a<1}(ax-a y/(1-a))$ と書けば分かる。よって (1139) の第一項に同じ改善が入る。$h=\mathcal H$ とし、$t_*=\rho/[(1+h)\log(e+h)]$ とすれば
$$
 \boxed{\qquad
 R_-\le \rho\big(\log(1+\mathcal H)+C_2\big).
 \qquad}\tag{1146}
$$
実際、$t_*\ge t_0$ の場合は $t_*$ で、二乗の交差項が $O(\rho)$ かつ $-\log\log$ が余分な対数を打ち消す。$t_*<t_0$ なら $t_0$ で第二項は零、第一項は $t_*$ の上界で抑えられる。関数 $\log(1+x)-\log\log(e+x)$ は $x\ge0$ で非減少である。

(1140) も同様に改善される。$r=R_*/\rho$ が十分大きいとして
$$
 t=\frac{C_3\rho}{r} e^{-r}
$$
を取る。$C_3$ を十分大きい絶対定数にすれば (1144) の右辺は $\rho(r-2)$ 以下である。この $t$ は $t_0$ 以上でなければならない。実際、未分割の式では $R_*\le R_-$ なので、$t<t_0$ なら単調性に反する。第194.1節の同じ事象で
$$
 Q(B)\ge1-\eta,\qquad
 \boxed{\quad P(B)\le \exp\{-c\exp(R_*/\rho)\}.\quad}\tag{1147}
$$
$Q$ による質量の大部分を引き受ける小さな集合を、最終観測より手前の剰余で特定できることが重要である。
