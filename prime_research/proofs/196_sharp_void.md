# 196　多項式の損失を外した空白の頻度

第190章の整数の下界を改良し、第176章の素数起点にも適用する。第195章の人工世界の境界が示唆する二重指数に、外側の定数以外の追加損失なしで到達する。**真の素数間隔の分布が二重指数だという主張ではない。**

## 196.1　結果

$\lambda_-,\lambda_+\ge0,\ u=\lambda_-+\lambda_+\ge1$ を固定する。$L=\log X$、
$$
 \mathcal E=([-\lambda_-L,\lambda_+ L]\cap\mathbb Z)\setminus\{0\},\qquad
 D=\{n:n+s\text{ は全て合成数}\ (s\in\mathcal E)\}.
$$
ある絶対定数 $C$ があり、十分大きい全ての $X$ で
$$
 \boxed{\begin{aligned}
 \#\{X<n\le2X:n\in D\}&\ge X\exp(-C e^{2u}),\\
 \#\{X<p\le2X:p\in D,\ p\ \text{は素数}\}
 &\ge \frac X{L}\exp(-C e^{4u}).
 \end{aligned}}\tag{1148}
$$
例えば $\lambda_-=0$ なら、下段は次の素数まで $uL$ を超える距離の頻度である。$X$ の下限は $\lambda_-,\lambda_+$ に依存してよい。

## 196.2　最も細い尺度のそばだけ刻みを粗くする

$b=0,1$ に応じて全整数の平均に $\theta(n)^b$ を掛けたものを $\mathcal L$ と書く。$\rho_*=(1-b/2)/2$。十分大きな $u$ だけ示せばよい。残りは同じ両側を含む固定の幅で下界を取り、定数を増やす。次の定数は全て絶対定数にできる。
$$
 \rho=\rho_*-1/u,\qquad
 t_{\rm top}=1/(10u),\qquad
 B=\lceil u/\rho_*+B_0\rceil,\qquad
 t_{\rm bot}=t_{\rm top} e^{-B}.
$$
$B_0$ は十分大きな固定整数で、後で決める。幅 1 の各対数区間 $[r,r+1]$、$r=0,\ldots,B-1$ を $n_r=(r+2)^2$ 等分する。小区間を $j$ で表し、長さ $a_j=1/n_r$、右端 $x_j$、$t_j=t_{\rm bot} e^{x_j}$ とする。よって
$$
 \sum a_j=B,\quad \sum a_j^2\ll1,\quad
 \sum a_j t_j\ll t_{\rm top},\quad
 J=\#\{j\}=O(B^3).
 \tag{1149}
$$

第190.2節の方法で $\psi_j\ge0$ を $(e^{-a_j},1)$ に取り、積分 1、$\int\psi_j^2\le 1/a_j+C_0$、各固定階の微分上界を $a_j^{-O(1)}$ とする。実際、区間長の $1-a_j$ 倍を使い、幅 $\asymp a_j^2$ の平滑化でよい。
$$
 w_j=a_j/B,\qquad
 F_j(x)=-w_j\int_{x/t_j}^\infty\psi_j(y)\,dy,\qquad
 Z_j(n+s)=\lambda_{F_j}(n+s).
$$
$c_2(F_j,F_j)=A_j=w_j^2\int\psi_j^2/t_j$、異なる尺度間は直交。独立な $N_j\sim{\rm Poisson}(u A_j)$ に対し
$$
 T=\sum_j t_j N_j,\qquad A=\exp\left(u\sum_j A_j\right).
$$
(1149) より
$$
 \mathbb E T\le u/B+C_1u/B^2,\qquad
 \operatorname{Var} T\le C_2 u t_{\rm top}/B^2\ll 1/u^2 .
 \tag{1150}
$$

## 196.3　費用の打ち切りを緩やかにする

$K_*>1$ は後で十分大きく固定する。$f(x)$ は $x\le\rho-K_*t_{\rm top}$ で 1、$x\ge\rho$ で 0、間は線形の関数とする。(1064) の各項に、選択の費用 $T_I$ で $f(T_I)$ を掛ける。これを $V$ と書く。位置を素数として凍結した際の係数は
$$
 f_1(x)= f(x)-\sum_j w_j f(x+t_j),\qquad
 |f_1(x)|\le\frac{\sum a_j t_j}{B K_*t_{\rm top}}\le\frac{C_3}{K_* B}.
 \tag{1151}
$$
$G(0)=1,\ \ell(G)\le1/(2u),\ c_G\le C_4 u$ の滑らかな関数を使う。$2\rho+2\ell(G),\ 2\rho+2t_{\rm top}$ は両方 $1-b/2$ より小さい。従って第176章と同じく (923) で
$$
 \mathcal L(V^2)=A\mathbb E f(T)^2+o(1),\qquad
 \mathcal L(V^2 1_{D^c})\le A u c_G\mathbb E f_1(T)^2+o(1).
 \tag{1152}
$$
位置 0 を追加する $b=1$ の場合は第176.2節による。まず $K_*$ を大きくして右の上界を $A/10+o(1)$ 以下にする。それから $B_0$ を大きくして、(1150) と Chebyshev により $\Pr(T\le\rho-K_*t_{\rm top})\ge9/10$ とできる。ここで $u$ はこれらの固定定数より十分大きく取った。よって $\mathcal L(V^2 1_D)\ge A/2$。台の端の確率自体を $u^{-2}$ 以下にする必要がなくなった。

## 196.4　多尺度の和に対する集中

$t_{\rm bot}=\delta$ と略記する。$b_j=\sqrt{A_j},\ s_j=c_4(F_j,F_j,F_j,F_j)^{1/4}$ と置く。$c_4\ge0$ は実一位置での四乗の極限から分かる。第190.3節で示した拡大則より
$$
 b_j\le C w_j a_j^{-1/2} t_j^{-1/2},\qquad
 s_j\le C w_j a_j^{-C'} t_j^{-1/4}.
$$
$C'$ は絶対定数。各 $r$ で小区間の個数も $a_j^{-1}$ も $r$ の多項式で、$t_j/\delta\ge e^r$ である。従って
$$
 b'=\sum_j b_j\ll 1/(B\sqrt\delta),\qquad
 s'=\sum_j s_j\ll 1/(B\delta^{1/4}).
 \tag{1153}
$$
二つの積の定数は $b_i b_j$ 以下、三つの積の定数の絶対値は $b_i s_j s_k$ 以下、四つでは $s_i s_j s_k s_l$ 以下である。三つの積ではどの位置の関数を最初に取ってもよい。

$Y_j=\sum_{s\in\mathcal E} Z_j(n+s)$、$Q'=\sum_{s\in\mathcal E}(\sum_j |Z_j(n+s)|)^2$ とする。次を示す。
$$
 \mathcal L\left(V^2\left(\sum_j |Y_j|+Q'\right)\right)
 \le C_5 A/(u\delta).\tag{1154}
$$
$Q'$ には指示なしの二乗に直すため、まず各 $j$ の $Q_j=\sum_s Z_j(n+s)^2$ を評価する。(1121) の型分けで、挿入した位置に $V$ の側から無、一つ、二つの関数が付く場合を分ける。触れない位置の合計は $A$ 以下。$0\le f\le1$ なので
$$
 \mathcal L(V^2 Q_j)\le
 A u (b_j^2+2b_j s_j s'+s_j^2(s')^2)+o(1).
$$
$Q'$ には $s$ と $n$ を合わせた測度上で三角不等式を使えるから
$$
 \mathcal L(V^2 Q')^{1/2}\le
 \sqrt{A u}\,(b'+(s')^2)+o(1).
$$
$Y_j^2$ の同一位置の項は $Q_j$ の分と一致する。異なる二位置の場合、各位置で $V$ の側から少なくとも一つの関数が来る必要がある。各位置での定数の総和の絶対上界は $2b_j b'+b_j(s')^2$。従って
$$
 \mathcal L(V^2 Y_j^2)^{1/2}\le
 \sqrt A\left[\sqrt u\,(b_j+s_j s')+u b_j(2b'+(s')^2)\right]+o(1).
$$
これらは挿入する関数が多くても二つなので (923) の台の条件を守っている。最後の式を $j$ で足し $\mathcal L(V^2)^{1/2}$ を掛け、$Q'$ の上界と (1153) を入れる。$B\asymp u,\ u\delta\le1$ から (1154) が従う。

## 196.5　重みを外す

(1122) の証明で $|x_j|=1$ 上の二次項を直接 $Q'/2$ とすれば
$$
 |V|\le (1+\lfloor\rho/\delta\rfloor)^J
             \exp\left(\sum_j |Y_j|+Q'/2\right).
$$
$0\le f\le1$ なので係数の和の評価は変わらない。前の因子の対数は $O(u^4)$。一方 $(u\delta)^{-1}=10 e^B\ll e^{u/\rho_*}$。(1154) と Markov により $D$ 上の $V^2$ の質量を $A/4$ 以上残しながら $V^2\le\exp(C_6 e^{u/\rho_*})$ に制限できる。$\theta(n)\le L+1$ と $A\ge1$ を使って (1148) を得る。$\square$

**対応する世界。** 第192章以降の境界は小素数を先に固定した有限剰余モデルである。本章は Möbius 約数和と位置平均の極限を使う。原理として一致する量は、費用 $\rho$ と、消去に際して少なくとも $\exp((\sqrt D-\sqrt M)^2/\rho)$ ほど必要な対数集中度である。個々の素数の真の空白率には上界を課していない。
