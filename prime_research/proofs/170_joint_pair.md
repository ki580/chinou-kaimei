# 170　長い空白を作りながら二点上界を四未満にする

この章の狙いは (1025) の余り $S$ が $O(L)$ 個ある場合にも、二つの指定点が共に素数になる重み付き確率の上界係数を 4 より小さく保つこと。Merikoski [arXiv:1811.03008v3](https://arxiv.org/abs/1811.03008v3) 第3節の Chen 型分解を使い、三因子の項は粗く処理する。第150章の MPZ や第162章の (1011) は使わない。

## 170.1　主張と定数の順序

第169章の記号で、和は $X<n\le2X,\ n\equiv b\bmod W$、$P_i$ は $n+h_i$ の素数指示関数。$J_0=I$ と置き
$$
 \mathcal N_r=\frac{X}{W} A(K_0/L)^{k-r}(K/L)^r J_r
 \qquad(r=0,1,2).
$$
任意の $\xi>0$ について、以下を同時に得られる。
$$
 \begin{aligned}
 \sum_n V^2 w&=(1+o(1))\mathcal N_0,\\
 \left|\sum_n V^2 w P_i-\mathcal N_1\right|&\le\xi\mathcal N_1,\\
 \sum_n V^2 w P_iP_j&\le(4-3\cdot10^{-5})\mathcal N_2
       \quad (i\ne j),\\
 \sum_{n:\ \exists s\in S,\ n+s\ {\rm prime}} V^2 w&=o(\mathcal N_0).
 \end{aligned}
 \tag{1040}
$$

具体的には、$h=1/100,\ a=1/(2(3+h)),\ b_1=a(1+h)$ とし
$$
 y=X^a,\quad z=X^{b_1},\quad D_0=X^{1/2-2\eta}.
$$
$\eta>0$ は十分小さく固定する。次に補題168の誤差 $\epsilon$ を $\xi$ と二点上界の余裕に応じて十分小さく固定し $\kappa$ を得る。$\rho,\tau,\alpha>0$ を十分小さく
$$
 2\alpha+2\rho+2\tau<\eta,\quad
 \alpha<\kappa/4,\quad 6\tau<\kappa/2,\quad
 2\alpha+2\rho+6\tau+0.44+3b_1<1
 \tag{1041}
$$
とする。この後 $k$ と関数を固定し、$B$ を選んで第169章の条件を課す。$Z$ は補題168で決まり、$W=X^{\alpha+o(1)}$。全ての主項は $X^{1-\alpha+o(1)}$ である。

## 170.2　移送の適用範囲

$V^2$ と $w^i$ または $w^{ij}$ に $1_{n\equiv b\bmod W}$ を掛ける。さらに任意に
$$
 R(n+h_j)=\sum_{d\in\mathcal D,\ d\le D_0} c_d\,1_{d\mid n+h_j},
 \qquad \max_d |c_d|\le X^{o(1)}
$$
を掛ける。$R$ が全ての整数で非負なら、その積に対し変数 $y'=n+h_i$ で (1033) が使える。実際、法は $W X^{2\rho}X^{2\tau}D_0\le X^{1/2-\eta}$、全て $Z$ と互いに素。法 $v$ ごとに $w$ の各約数と $d$ は $v$ を割るため固定 $k$ で $X^{o(1)}$ 通り。$V^2$ の展開の絶対値和を全て使っても $X^{6\tau}$ 以下である。各項の進行列を合わせると空か一つの剰余になる。従って (1032) を満たす。非負性は単元群の全ての点で保たれる。

従って例えば $w^{ij}$ で
$$
 \sum_n V^2 w^{ij}P_i R(n+h_j)=
 (1+O(\epsilon)+o(1))\frac{X}{\varphi(W)L}
   \mathbf E_i[V^2 w^{ij} R(n+h_j)]
 +O_{\eta,\epsilon}(X^{1-2\kappa}).
 \tag{1042}
$$
これは $\theta(n+h_i)=P_i(L+O(1))$、$b+h_i$ は $W$ の単元、単元群で $n\equiv b\bmod W$ の確率が $1/\varphi(W)$ であることによる。$w^i$ にも同じ式が使える。$R=1$ とすれば (1037) より (1040) 第二式。第一式と最後の式は 169.4、(1037)、$m\ll L$、$n+s_r$ が素数なら $V=V_r^*$ から従う。

## 170.3　正負二つの線形篩を移す

$n+h_j$ に対し、$p\le y,\ p\nmid WZ$ の素因数がない指示関数を $U_0$、$y<p\le z,\ p\nmid WZ$ の相異なる素因数の数を $N$ とする。任意の整数 $N\ge0$ で $1-N/2+\binom N3/2\ge0$ なので
$$
 \sum_n V^2 w P_i P_j
 \le S_1-\tfrac12 S_2+\tfrac12 S_3,\qquad
 (S_1,S_2,S_3)=\sum_n V^2 w^{ij}P_i U_0(1,N,\tbinom N3).
 \tag{1043}
$$
共に素数のときは $w=w^{ij}, U_0=1,N=0$。それ以外は非負性を使った。

用いる外部定理は一次元線形篩（Merikoski Lemma 14 に引用された形、または Friedlander–Iwaniec, *Opera de Cribro*, 第11–12章）。$F,f$ は (956) の線形篩関数。$g$ は (1038) のもの。$p\mid WZ$ では $g(p)=0$ とし、線形篩を使うときだけ $p>y$ でもゼロに延長する。$p>x$ では $g(p)\le1/(p-1)$ なので、篩の一次元条件は Mertens の公式から一様に成立する。$p>x$ で $h_i-h_j$ を割るものは $O(1)$ 個、$Z$ は 1 または無限大へ向かうので
$$
 V_g=\prod_{p\le y}(1-g(p))=(1+o(1))K e^{-\gamma_E}/(aL).
$$

水準 $D'=D_0$ または $D_0/p,\ y<p\le z$、$s'=\log D'/\log y>1$ とする。平方因子を持たず $r\le D'$、全素因数が $y$ 以下で $WZ$ と互いに素な $r$ に対する $1_{r\mid n+h_j}$ の線形結合で
$$
 R^-_{D'}\le U_0\le R^+_{D'},\qquad
 \langle R^+_{D'}\rangle\le V_g(F(s')+o(1)),\qquad
 \langle R^-_{D'}\rangle\ge V_g(f(s')-o(1)).
 \tag{1044}
$$
ここで $\langle\cdot\rangle$ は $1_{r\mid n+h_j}$ に $g(r)$ を入れた値。係数は定数項以外 $O(1)$、定数項も $O(L)$ でよい。

**(1044) の形式の確認。** 通常の線形篩の誤差 $\sum |r_d|$ を許す形からも直接出る。許された素数の部分集合 $\mathcal A$ の積を入力とし、全ての確率分布 $\pi$ を考える。線形篩の上界は
$$
 \max_\pi\left(\mathbb E_\pi U_0-\sum_r
   |\mathbb E_\pi 1_{r\mid\prod_{p\in\mathcal A}p}-g(r)|\right)
 \le V_g(F(s')+o(1)).
$$
他の素因数を含む誤差はゼロ。絶対値和を $|c_r|\le1$ による線形汎関数の最大にし、有限次元の minimax を使って $\max_\pi\min_c$ を交換する。よって各入力に対して同時に上界となる、右辺に $\sum_r c_r(1_{r\mid\cdot}-g(r))$ を加えた式がある。下界も同様。$\sum_r g(r)\le\prod_{p\le y}(1+g(p))\ll L$。許された素数がどれだけ割るかしか使わないので、全ての整数で点ごとの不等式になる。

$S_1$ には $R^+_{D_0}$ を使う。$S_2$ には
$$
 R^\pm=\sum_{\substack{y<p\le z\\p\nmid WZ}}1_{p\mid n+h_j}R^\pm_{D_0/p}
$$
を作り、$R^-$ を $R^+-(R^+-R^-)$ として右辺の**非負の二つの関数**それぞれに (1042) を使う。各法 $pr$ で $p$ は一意であり係数条件を満たす。(1038) より平均の置換誤差は $Y_{ij}$ に対し $O(L^{-6})$ に係数絶対値の $g$ 平均を掛けるだけである。後者は $O(L)$、$p$ の和は $\sum_{y<p\le z}g(p)=O(1)$。従って $o(Y_{ij}V_g)$。また (1044) より、非負の二つの関数それぞれの $g$ 平均は $O(V_g)$ となる。ここで $p>y$ の $g(p)$ は (1038) の元の値である。従って符号を戻しても (1042) の相対誤差に由来する額は $O(\epsilon)\mathcal N_2$ で足りる。

素数の逆数和の部分和分を使い
$$
 \frac{S_1-S_2/2}{\mathcal N_2}
 \le\frac{e^{-\gamma_E}}a\left[
 F\left(\frac{1/2-2\eta}a\right)
 -\tfrac12\int_a^{b_1}f\left(\frac{1/2-2\eta-t}a\right)\frac{dt}t
 \right]+O(\epsilon)+o(1).
 \tag{1045}
$$
$\eta\downarrow0$ での角括弧とその前の係数の積は、$sf(s)=2e^{\gamma_E}\log(s-1)$（$2\le s\le4$）より
$$
 4+\int_0^h \frac{\log(1+u)}{2+u}
        \left(4-\frac{6+2h}{1+h-u}\right)\,du
 \le 4-0.45h^2 .
$$
実際、減少幅の下界には $\log(1+u)\ge u/(1+h)$ を使えばよい。

## 170.4　三つの因子を先に固定する

$G$ は第169章で $c_G<10$ とできる。例えば長さ $0.105$ の直線的減衰を平滑化する。$P_iU_0=1$ なら $\lambda_G(n+h_i)=\lambda_G(n+h_j)=1$。従って $l=p_1p_2p_3$、$y<p_1<p_2<p_3\le z$ として
$$
 S_3\le\sum_{p_1<p_2<p_3}
 \sum_{n:\ l\mid n+h_j} V^2 w^{ij}
 \lambda_G(n+h_i)^2\lambda_G(n+h_j)^2.
$$
ここで $p_1,p_2,p_3$ は全ての約数和に現れる素数より大きい。169.4 を使う。加法誤差は三素数の組を $X^{3b_1}$ としても (1041) で $o(\mathcal N_2)$。主項は (1037) より
$$
 \frac{S_3}{2\mathcal N_2}
 \le \frac{c_G^2}{12}\left(\sum_{y<p\le z}1/p\right)^3+o(1)
 \le \frac{100}{12}\log(1+h)^3+o(1)\le0.084h^2+o(1).
$$
$\lambda_G$ を粗い上界に使っても、幅 $h$ の三乗の損失しかない。(1045) の利得は二乗。従って $\eta$ と $\epsilon$ を十分小さくすれば差し引きで $3\cdot10^{-5}$ 以上改善する。(1040) が従った。$\square$

**精度の意味。** 係数の数値を最適化していない。本章で必要な性質は、絶対定数として 4 より小さく、しかも $|S|\le\delta L$ の余分な位置を消しながら成立すること。これは一つの空白が作れるだけでは出ない。
