# 186　任意の被覆のあと、選んだ候補だけで密度を上げる

第181章の前処理を、既に小素数で大部分を覆ってある状況に変更する。これにより、短い間隔の列と非常に大きな空白を直接つなげられる。指定位置の数 $t$ はゆっくり増えてもよい。

## 186.1　補題

$L=\log X,\ v=\log L$。$A\ge1,\ 0<\epsilon,\zeta,\omega<1/10$ を固定する。ある $\alpha,\delta>0$ と整数 $t_0$ がある。$x=\alpha L,\ q\le L^A$、第181.2節と同様に選ぶ例外素数 $Z\nmid q$（または $Z=1$）に対し
$$
 W_0=\operatorname{lcm}\left(q,\prod_{p\le x,\ p\nmid Z}p\right).
$$
$[-L v^3,L v^3]$ の整数位置のどの集合 $\mathcal B$ でも、任意の剰余 $b\bmod W_0$ でもよい。残存集合 $\mathcal R=\{s\in\mathcal B:(b+s,W_0)=1\}$ が $|\mathcal R|\le\delta L$ を満たすとする。その任意の部分集合 $\mathcal T$ と実数 $\mu$ に対し
$$
 t_0\le t=|\mathcal T|\le L/v^2,\qquad
 1\le\mu\le(1/4-\epsilon)\log t
 \tag{1105}
$$
とする。

十分大きい全ての $X$ で、$(X,2X]$ の整数 $n\equiv b\bmod W_0$ 上の確率分布が存在し、$P_s=1_{n+s\ {\rm prime}}$ に対して
$$
 \begin{split}
 \Pr(\exists s\in\mathcal B\setminus\mathcal T:\ P_s=1)&\le v^{-5},\\
 \left|\mathbb E P_s-\mu/t\right|&\le\zeta\mu/t\quad(s\in\mathcal T),\\
 \mathbb E P_sP_j&\le C_\epsilon(\mu/t)^2
 \quad(s\ne j,\ s,j\in\mathcal T).
 \end{split}\tag{1106}
$$
任意の固定 $D>0$ で確率が $L^{-D}$ 以上ある事象は、$X$ が十分大きければ $X^{1-\omega}$ 個以上の $n$ で起こる。定数 $C_\epsilon$ は $\epsilon$ だけで決められる。$q$ 固定でなければ $Z$ を選ぶ際に第181.2節の Siegel の議論で $A$ を考慮する。

## 186.2　二つの費用制限

(1096) の証明の変更点を明記する。$\rho_1=1/4-\epsilon/2,\ \rho_0=\epsilon/8$、$\gamma>0$ を十分小さくして
$$
 2(\rho_0+\rho_1)+2\gamma<1/2,\qquad 4(\rho_0+\rho_1)<1.
$$
この余裕に応じて第168章の精度 $\zeta/20$、台指数は左辺第一と $1/2$ の中間で $\kappa$ を定める。$\alpha$ は両式の余裕の $1/10$、$\omega/4$、$\kappa/4$ より小さくする。$Y=L^{100(A+1)}$ とする。第183章の $Y$ を大きくしても各上界に問題はない。

$t\le v^{100/\epsilon}$ の場合、二つの $\mathcal T$ の位置の差を割る $x<p\le Y,\ p\nmid W_0 Z$ の全てについて、両者だけでなく $\mathcal T$ 全体を避ける $n$ の一剰余を追加指定する。$p>t$ なので可能。各差を割るものは高々一つ、追加の積は $X^{o(1)}$。ほかの場合は追加なし。新しい第一層の法を $W_*$、剰余を $b_*$ と書く。$W_*=X^{\alpha+o(1)}$、$K_*=K(W_*)\sim e^{\gamma_E}v$。第一層で改めて残る点のうち $\mathcal T$ 以外を $\mathcal S$ と書く。

第二層は $P_1=\prod_{p\le Y,\ p\nmid W_*Z}p$。$K=K(W_*P_1)\asymp_A v$、$K/K_*$ は有界。第三層は $p>Y,\ p\nmid Z$。第二層では再び (1091) を使う。今回、$\mathcal G$ は $n\equiv b_*\bmod W_*$ とする。

$\mathcal S$ と $\mathcal T$ をそれぞれ群 0 と群 1 とする。(1096) で選択の費用を二群で別々に制限し、$T_i(\nu)\le\rho_i$ を同時に課す。両群とも (1093) と、$t_{ij}=t_{i1}e^{-a(j-1)}$、$w_{ij}=(z_i-1)/J_i$ を使う。$a>0$ は十分小さく固定。
$$
 \begin{array}{c|ccc}
 i& z_i&J_i&t_{i1}\\ \hline
 0&0&1+\lfloor v/(3a)\rfloor&c_0/\log v\\
 1&\sqrt{\mu L/(K_*t)}&1+\lfloor (1-\epsilon)\log t/a\rfloor&c_1
 \end{array}
 \tag{1107}
$$
$c_0,c_1$ は小さい正定数。特に $z_1\ge1$。登場位置数は $M\ll L^{1/3}\log v+t^{1-\epsilon}$、従って $M\le L/v^D$ が任意固定の $D$ で最終的に成立。(1092) で $B\gg L^{\min(\epsilon,1/2)}/v$、係数の大きさにも問題はない。$u_s$ を (1099) の通り定めると
$$
 u_s\ll L^{-1/2}\ (s\in\mathcal S),\qquad
 u_s\ll t^{-\epsilon}\log(2t)\ (s\in\mathcal T).
 \tag{1108}
$$

## 186.3　剰余の平均

$W_*$ の一剰余の下で、第二層の後の残存位置を $I$、$A_I=\prod_{s\in I}(1+u_s)$。この重みを付けた確率を考える。第二層の一素数の剰余を変えると $\log A_I$ の変化は
$$
 O(v^3 L^{-1/2})+O(t^{-\epsilon/2})
$$
以下。実際、位置全てでは $O_\alpha(v^3)$ 個が変わるが、$t\le v^{100/\epsilon}$ なら $\mathcal T$ の中では二つ以下しか変わらない。大きな $t$ では (1108) の指数の余裕が十分ある。第182.2節の逐次条件付けを使う。以下の $o_*(1)$ は $t_0$ と、その後 $X$ の下限を十分大きく取れば一様に小さくなる量。任意の $s\in\mathcal T$ で
$$
 \Pr_A(s\in I)=(1+o_*(1))K_*/K,\qquad
 \Pr_A(s,j\in I)\le(1+o_*(1))(K_*/K)^2
 \quad(s\ne j\text{ in }\mathcal T).
$$
後者の元の確率では共通の素因数があっても $1+O(1/x)$ 倍までである。従って $D_1=|I\cap\mathcal T|$ は任意固定の $\xi>0$ について、$D_1\le (1+\xi)tK_*/K$ を確率 $1-o_*(1)$ で満たす。第二層の剰余を固定した後の (1094) の対角分布では二群の費用は独立である。

群 0 では残存位置がどの場合も高々 $\delta L$。従って
$$
 \mathbb E_* T_0\le(1+o(1))\frac{\delta K}{J_0(1-e^{-a})}\le\rho_0/2
$$
となるよう $\delta$ を決める。(1100) と同じ評価で $c_0$ を小さくすれば $\Pr_*(T_0>\rho_0-2t_{01})\le v^{-30}$。群 1 の良い場合には
$$
 \mathbb E_* T_1\le(1+o(1))(1+\xi)\frac{\mu}{J_1(1-e^{-a})}
 \le\rho_1-c_\epsilon'
$$
である。実際 $(1/4-\epsilon)/(1-\epsilon)<1/4-\epsilon/2$ なので $a,\xi$ を小さく固定できる。$c_\epsilon'>0$。$c_1$ を小さくすれば $\Pr_*(T_1>\rho_1-2t_{11})$ を任意の固定精度 $\xi'>0$ 以下にできる。凍結で位置を除いてもこれらの上界は変わらない。

## 186.4　移行の確認

第184.2節の四種類を再び使う。第一層では剰余の列挙は一つ、法だけに $X^{\alpha+o(1)}$ が掛かる。整数平均での加法誤差は $O(X^{4(\rho_0+\rho_1)-1+o(1)})=o(W_*^{-1}L^{-D})$、(1033) の加法誤差も $O(X^{-2\kappa})=o(W_*^{-1}L^{-D})$。任意固定 $D$ に対して成立する。第二層の (1091) の誤差には第一層を固定する確率 $1/W_*$ または $K_*/W_*$ を掛けてよい。第一層で既に落ちた位置は素数にはならない。

$A_*=\mathcal E[1_{\mathcal G}A_I]$ とする。$(1-o_*(1)-O(\xi'))A_*\le\mathbb E W\le(1+o(1))A_*$、ここで $W$ は二群で作った (1096)。$A_*\ge1/W_*$。一つの $s\in\mathcal T$ に素数を指定するときの主項の $\mathbb E W$ で割る前の大きさは
$$
 A_*\,\frac{K}{L}\,\frac{K_*}{K}\,z_1^2=A_*\mu/t .
$$
相対誤差は (1033) の精度と $o_*(1)+O_A(\xi')$。実際、$s\in I$ の確率は定数以上で、群 1 の悪い場合の確率は $o_*(1)$、$2+z_1\le3 z_1$、群の費用の制限が別々なので凍結時も他群の分布を変えない。二位置では (1097) の上限が規格化前に高々 $(1+O(\zeta)+o_*(1)+O_A(\xi'))A_*\gamma^{-1}(\mu/t)^2$。よって $\xi'$ と $o_*(1)$ を十分小さくすれば $\mathcal T$ で (1106) が従う。$C_\epsilon=5/\gamma$ としてよい。

$\mathcal S$ の一つを凍結すれば群 0 の係数は $T_0\le\rho_0-t_{01}$ で正確にゼロ。群 1 の良否と無関係に残る確率は $v^{-30}$ 以下。和を取ると $\ll\delta K v^{-30}+o(v^{-10})$。最後に (1098) の改訂版は $\mathbb E W^2\le W_*^{-1}\exp(O((M+1)v))$。従って確率 $L^{-D}$ 以上の事象は $X^{1-\alpha-o(1)}$ 個以上の整数で起こる。$\square$

**二群に分けた理由。** $t$ が $v$ に比べて小さい場合でも、群 0 の不要な素数を $o(1/v)$ の精度で消したい。全体で一つの閾値にすると、群 1 の固定精度の誤差がここに入る。別の閾値を使うことで漏れを遮断した。
