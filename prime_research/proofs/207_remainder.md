# 207　増やす向きでも、残りの費用を数えられる

第195章は素数の候補を減らす方向の評価を、振幅自身との内積で得た。増やす方向ではその内積が小さくても観測値が大きくなりうる。ここでは Cauchy–Schwarz の各項に、**成分を取り去る前に残っていた費用**を用いる。この選び方で増減が混じった場合にも同じ上限が出る。

## 207.1　結果

第192章の剰余の世界で下端を $L^{100}\le T\le X$ に変える。$t=\log T/L,\ K_T=\prod_{p\le T}(1-1/p)^{-1}$、$\beta=K_T/L$。全ての箱を合わせた位置数を $N\in[1,L^2]$ とする。
$$
 R=\sum_r(\sqrt{M_r}-\sqrt{D_r})^2,\qquad
 D_r=\beta N_r,\qquad H=\rho/t .
$$

**定理207.** 絶対定数 $C$ により
$$
 \boxed{\qquad R\le
 \rho\left[\log\left(1+\min\left(N,\frac{H}{\log(e+H)}\right)\right)+C\right].
 \qquad}\tag{1201}
$$
特に、どれほど小さいもとの平均の箱に目標を集中させても、平方根の変化量の二乗和は $\rho(\log N+O(1))$ 以下である。位置数を大きく取れるときにも $\rho(\log(1+H)-\log\log(e+H)+O(1))$ 以下。後者の二次項は第195章での消去と同じである。各位置を一つの箱にしてよい。

## 207.2　調和和

$t_d=\log d/L$ とし、$d$ は全素因数が $T$ より大きい平方因子のない数とする。$x\in[0,\rho],\ \lambda\ge0$ に対して
$$
 \begin{split}
 \beta\sum_{0<t_d\le x}\frac1{\varphi(d)(t_d+\lambda)}
 &\le\log(1+x/(t+\lambda))+C_1,\\
 \beta\sum_{x/2<t_d\le x}\frac1{\varphi(d)(t_d+\lambda)}
 &\le C_1 .
 \end{split}\tag{1202}
$$
$x<t$ なら和は空。第一式は第192.3節の上限を $X^x$ に変えて得る。最初の積分は $1/(xL)$ までで、$K_T\prod_{T<p\le X^x}(1+1/(p-1))\ll xL$ より有界。次の $1/\log T$ までは $\int_{1/(xL)}^{1/\log T}e^{-z\lambda L}dz/z+O(1)$、以降も有界である。第二式は各項の $1/(t_d+\lambda)$ を $2/x$ で押さえ、同じ積を使う。

$B=\log(1+\rho/(t+\lambda))$ と置き、$C_2$ を十分大きい絶対定数として
$$
 A=B-\log(1+B)+C_2,\qquad
 W(y)=A+\frac{B y}{4\rho}\quad(0\le y\le\rho)
$$
とする。次が要点である。
$$
 \beta\sum_{0<t_d\le x}
 \frac1{\varphi(d)(t_d+\lambda)\,W(x-t_d)}\le1 .
 \tag{1203}
$$
実際、$t_d\le x/2$ では分母の $W$ を $A+Bx/(8\rho)$ に、$t_d>x/2$ では $A$ に落とす。(1202) から上界は
$$
 \frac{\log(1+x/(t+\lambda))+C_1}{A+Bx/(8\rho)}
       +\frac{C_1}{A}.
$$
分母の比は有界であり、
$$
 \log(1+x/(t+\lambda))
 \le B-\log(1+B)+Bx/(8\rho)+O(1)
$$
である。これは $z=x/\rho$ として $(1+B)(e^{-B}+z)e^{-Bz/8}\ll1$ から出る。よって $C_2$ の選び方で (1203) が成り立つ。

## 207.3　残りの費用の付け方

第195章の $F_{s,d}[a]$ は $ad\le X^\rho$ で、$t_a+t_d$ がその成分の使用した費用である。第192.2節の $\widetilde F_s$ について $a$ ごとに $x=\rho-t_a$ として (1203) と Cauchy–Schwarz を使う。
$$
 \beta\left\|\sum_{d>1}\frac{F_{s,d}[a]}{\sqrt{\varphi(d)}}\right\|^2
 \le\sum_{d>1}(t_d+\lambda)W(\rho-t_a-t_d)\|F_{s,d}[a]\|^2 .
 \tag{1204}
$$
添字が異なる $a$ の項は直交する。$F-\widetilde F_s$ のもう一つの部分の二乗には $\beta\ll t\le t_d$ を使う。従ってそちらは同じ右辺の $W$ を絶対定数だけ増やせば足りる。以下 $A$ にこれを含める。

$h=ad$ ごとに、(1134) を $F[h]$ だけに適用する。$W$ はこの段階で共通の値なので
$$
 \beta\sum_s\|F-\widetilde F_s\|^2
 \le\sum_h\left((1+O(1/T))t_h+\lambda N\right)
       W(\rho-t_h)\|F[h]\|^2 .
 \tag{1205}
$$
ここで $\sum_{ad=h,\ d>1}\|F_{s,d}[a]\|^2\le\|F[h]\|^2$ である。$A\ge B/4$ ゆえに $uW(\rho-u)\le\rho A$ が $0\le u\le\rho$ で成り立つ。逆三角不等式と (1132) を使うと
$$
 R\le\rho A+O(\lambda N(1+B))+O(L^{-40})
 \tag{1206}
$$
となる。$\rho<t$ なら $F$ は定数で $R=0$、それ以外では最後の誤差は $O(\rho)$ に入る。

$\lambda=0$ から $H$ による上限を得る。$\lambda=\rho/(N\log(eN))$ から $B\le\log(1+N\log(eN))$、$B-\log(1+B)\le\log N+O(1)$、$\lambda N(1+B)\ll\rho$ を得る。二つの小さい方を取ると (1201) が従う。$\square$

## 207.4　同じ議論で得られる安定性

$A\ge B/2$ となるように $C_2$ を採れば、(1205) では
$$
 u W(\rho-u)\le\rho A-\tfrac14 B(\rho-u).
$$
従って $\lambda=0$、$H\to\infty$ で (1201) の $H$ による上限と $O(\rho)$ の差しかない場合、
$$
 \rho-\mathscr E(F)\ll \rho/\log H .
 \tag{1207}
$$
これは増やす向きにも成り立つ。成分の費用の分布は $\rho$ に近づく一方、上からの打ち切りそのものによって $-\log\log$ の損失を生じる。
