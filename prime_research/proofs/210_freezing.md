# 210　個数の誤差を有界に保つ

## 210.1　重み

第209章で $E$ の目標を実数 $b\ge0$ に替え、
$$
 R=(\sqrt b-\sqrt d)^2+d_0,\qquad
 B=\lceil R/R_*+B_0\rceil,\qquad
 \rho=R_*-1/B,\qquad t_{\rm top}=1/(10B),\quad
 \delta=t_{\rm top}e^{-B}.
$$
$B_0$ は後で固定する定数。以下 $B$ は十分大きく、$b+d+d_0\le 2CB$、$e^B v^{950}\le |G|$（空でない各 $G=E,F$）とする。$B\le v$ であり、$t_{\rm top}\le10^{-8}$ を仮定してよい。第196.2節の (1149) で $t_{\rm bot}=\delta$ として $a_j,t_j,\psi_j$ を取る。$\delta L\gg v^{946}$、$a_j\ge v^{-3}$。第197章の $Z_j=Z_{\psi_j}$ を使い、
$$
 d_E=d,\quad d_F=d_0,\qquad z_E=\sqrt{b/d},\quad z_F=0,\qquad
 w_{Gj}=(z_G-1)a_j/B,\qquad
 u_G=\sum_j w_{Gj}^2\mathbb E Z_j^2
$$
とする。一位置での平均は第三層の一様平均である。$|w_{Gj}|\le L$、$h_G=|z_G-1|/B$ と書いて
$$
 u_G\ll h_G^2\beta/\delta\ll v^{-900}.\tag{1213}
$$
前の不等式は (1156) と $\sum a_j/t_j\ll1/\delta$、後の不等式は $d_G h_G^2\le R/B^2\ll1/B$ と $|G|$ の下限から出る。

第一層の良い剰余 $\mathcal G$ には第182.1節で $\Delta=v^{-60}$ とし、$E,F$、指定の小箱全部に (1087) を課す。空の箱は外す。(1088) から $\nu=\Pr(\mathcal G)=(1-o(1))/q$。各第一層の剰余で残る位置を $I_0$、第二層まで残る位置を $I$ とする。$s$ の属する集合 $E,F$ の別を $G_s$ で表し
$$
 A=\prod_{s\in I}(1+u_{G_s}),\qquad
 A_0=\mathbb E_{0,1}1_{\mathcal G} A\ge\nu .
$$
第一・第二層で $1_{\mathcal G} A$ に比例する確率を $\Pr_A$ とする。$\mathcal H$ を $E,F$ または小箱の一つとし $d_{\mathcal H}=K(q)|\mathcal H|/L$。第182.2節の証明で
$$
 \frac K L|I\cap\mathcal H|\ll d_{\mathcal H}\quad\text{常に},\qquad
 \frac K L|I\cap\mathcal H|=d_{\mathcal H}(1+O(v^{-60}))
 \quad\text{全て同時、例外確率}\ll v^{-100}
 \tag{1214}
$$
となる。実際第二層の一素数で剰余を替えたときの $\log A$ の変化は $O(v^{23-900})$。一位置・二位置の残存確率による分散評価と小箱の個数を考慮しても十分な余裕がある。

$T$ は選んだ位置の費用 $t_j$ の和、$k$ は選んだ位置数とする。積の係数を
$$
 c(T,k)=f(T)g(k e^{-B})
$$
とする。$0\le f,g\le1$ は滑らかで、$f$ は $0\le T\le\rho-t_{\rm top}$ で 1、$T\ge\rho$ で 0、遷移は固定の滑らかな関数を長さ $t_{\rm top}$ に縮小して作る。$g$ は $[0,C_0]$ で 1、$[2C_0,\infty)$ で 0、$C_0\ge1$ も後で固定する。負の側の延長は第211章で使う。$V$ は (1162) の第一式で $E_0$ を $I_0$ とし、$f$ を $c$、各 $Z_{j_s}$ を $w_{G_s j_s}Z_{j_s}$ に替えたもの。$W=1_{\mathcal G} V^2$ とする。位置数には
$$
 k\le M=\lceil 2 C_0 e^B\rceil\ll L/v^{947}
$$
を課してよい。

## 210.2　一次と対の観測

$D_j c(T,k)=c(T+t_j,k+1)$、$\mathcal D_G=1+\sum_j w_{Gj}D_j$ とする。$s\in I_0$ について $V_s$ は $s$ を選ばず $c$ を $\mathcal D_{G_s}c$、$U'_D$ を $U'_{D\cup\{s\}}$ に替えたもの。二位置では両方の操作を施した $V_{st}$ を使う。$I_0$ の外ではこの二つは 0 とする。素数なら $Z_j=1$、$P_1$ の素因数はないので、当該の一位置または両位置が素数なら $V$ と等しい。次が全域で成り立つ。
$$
 \mathcal D_G c=z_G c+O(h_G),\qquad
 |\mathcal D_G\mathcal D_H c|\ll (z_G+h_G)(z_H+h_H).\tag{1215}
$$
第一式は $\sum_j a_j(t_j/t_{\rm top}+e^{-B})\ll1$ から出る。二つ目は $\mathcal D_G-z_G=\sum w_{Gj}(D_j-1)$ で展開し、$c$ の二階の差を二つの増分の積の定数倍で抑える。従って両方が $F$ に入るときも $O(B^{-2})$ まで下がる。

$P(n)$ は素数指示関数、$J=Z_{0,1/10}$ は (1093) の補助関数とする。整数平均 $\mathbb E_n$ は全整数 $(X,2X]$ を分母 $X$ で取る。使う非負の観測量は
$$
 W,\quad \theta(n+s)1_{\mathcal G} V_s^2,\quad
 1_{\mathcal G} V_{st}^2 J(n+s)^2 J(n+t)^2 .\tag{1216}
$$
二つ目を $L$ で割れば $\mathbb E_n W P(n+s)$ の相対誤差は $O(1/L)$。三つ目は $W P(n+s)P(n+t)$ 以上である。ここで $s\ne t$。二つの上界篩を置いたときは素数付きの移行を使わずに済む。

これらを第184.2節のように剰余へ移す。二つ目の大きい素因数の法は $X^{2\rho}$ 以下、(1196) の射影数と法ごとの係数絶対値和はともに
$$
 \exp(O(L/v^{20}+Nv+(M+1)v^3))\le X^{O(v^{-4})}
$$
である。実際に指定する位置・尺度と第一層の剰余を数え、第二層は選べる素数の個数が $N$ 以下の因子ごとに $e^{O(Nv)}$、第三層は射影された法の素因数を各約数に高々 $v^2$ 個ずつ割り振る。固定した射影への寄与ではその法の外の割当ては不要である。第209.2節が使える。他の二つは第三層で $X^{2\rho+4/10}<X^{0.92}$ 以下のため端点の誤差で十分。剰余で $U'$ を $U$ に替える費用は $O(e^{-N/3})$。第182.3節の評価で六因子まで許すなら $16$ の代わりに $64$ を使う。項数・絶対平均を含む損失は $\exp(O((M+1)v))$。従って二つ目の相対誤差 $O(v^{-10})$ のほか、全ての加法誤差は各観測につき $O(A_0 L^{-100})$ でよい。

## 210.3　対角成分

第一・第二層を固定し、第三層だけ各位置を独立にした計算を行う。第209.3節から全ての計算に対し剰余の本来の平均との誤差は $O(A L^{-100})$。各 $s\in I$ で $0,j$ に重み $1,w_{G_s j}^2\mathbb E Z_j^2$ を与えて独立に選ぶ確率を $\Pr_*$ とする。$0$ は選択しないことを表す。$T,k$ はこの選択の費用と個数である。$W$ の第三層の平均は $\mathcal G$ 上で $A\mathbb E_* c^2$。また (1214) の良い場合、(1149),(1156) から
$$
 \mathbb E_* T\le R/B+O_C(1/B),\qquad
 {\rm Var}_* T\ll_C B^{-2},\qquad
 \mathbb E_* k\ll_C e^B .\tag{1217}
$$
実際 $\sum|I\cap G|\beta(z_G-1)^2=R(1+O(1/v))$、
$\sum_j a_j^2\int\psi_j^2\le B+O(1)$、
$\sum_j t_j a_j^2\int\psi_j^2\ll t_{\rm top}$ を使う。個数の方は (1213)。$C_0$、次いで $B_0$ を十分大きく固定すれば Markov と Chebyshev で $\mathbb E_* c^2\ge9/10$。よって
$$
 0.8 A_0\le\mathbb E_n W\le 1.1 A_0.\tag{1218}
$$

$s$ における $\theta$ 付きの平均では、下の二層は $K1_{s\in I}$ を掛け、第三層では $s$ を外した独立計算にできる。$\mathbb E_*^{(-s)}$ でその選択からも $s$ を外すことを表す。従って $1_{\mathcal G}$ を除いた主項は
$$
 K1_{s\in I}\frac{A}{1+u_{G_s}}
       \mathbb E_*^{(-s)}(\mathcal D_{G_s} c)^2 .
$$
$\mathbb E_*^{(-s)}c^2=\mathbb E_* c^2+O(u_{G_s})$。これを $L$ で割り、(1214),(1215),(1218) を使い全ての $s\in G$ を足す。$W$ で重み付けした確率を添字 $W$ で表すと
$$
 \left|\mathbb E_W S_G-d_G z_G^2\right|
 \ll_C d_G\left(z_G^2 v^{-10}+z_G h_G+h_G^2\right)+L^{-90}.
 \tag{1219}
$$
特に
$$
 \left|\mathbb E_W S_E-b\right|\ll_C\sqrt{b/B}+1/B,\qquad
 \mathbb E_W S_F\ll_C 1/B .
$$
第三の観測は下の層で $s,t\in I$ を課し、第三層では $s,t$ のそれぞれで $\mathbb E J^2\ll\beta$ を掛ける。$\mathcal H\subset G,\ \mathcal K\subset H$ は各集合自身または小箱とする。$G,H$ は各々 $E,F$ のいずれかで同じでもよい。(1214) の常に成り立つ上限だけで
$$
 \mathbb E_W\!\!\sum_{\substack{s\in\mathcal H,\ t\in\mathcal K\\s\ne t}}
 P(n+s)P(n+t)
 \ll_C d_{\mathcal H}d_{\mathcal K}(z_G+h_G)^2(z_H+h_H)^2+L^{-90}.
 \tag{1220}
$$
従って $\mathbb E_W S_E^2\ll_C B^2$、$\mathbb E_W S_E S_F\ll_C1$ となる。後者で $B$ を一つも失っていないことが大切である。
