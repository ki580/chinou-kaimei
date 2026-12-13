# 76　線形観測後に残る篩

## 76.1　大きい素数を一つ加える

第74章で得た $H,\kappa,z$ を固定し、
$$
 F_\lambda(r)=\sum_{w\bmod r}\int_H g_\lambda(h+wz/r)\,dh,\qquad
 F_\lambda^\circ(r)=F_\lambda(r)-P_\lambda(H).
 \tag{593}
$$
$F_\lambda^\circ(r)$ は $w\ne0$ の和。ここでの $r$ は奇数。$F_\lambda(r)$ は $P_\lambda(H)$ を定数項として含む。大きい素数の一段を $\mathcal P=\{p:e^m<p\le e^{2m}\}$ とする。

**補題76a.** $r$ は (517) を満たす。$\lambda_0/2\le\lambda'<\lambda\le\lambda_0$、$\Delta=\lambda-\lambda'$。ある固定 $P,C,c_1>0$ について
$$
 m\ge P\log N,\quad Lm\le c_1 N\Delta
 \quad\Longrightarrow\quad
 \mathbb E_r\sum_{p\in\mathcal P,\ p\nmid r}\frac{F_\lambda(rp)-F_\lambda(r)}p
 \le C L\sqrt{\frac{Lm}{N\Delta}}\,\mathbb E_r F_{\lambda'}(r)
                 +O(\kappa N^{-2}) .
 \tag{594}
$$
定数は (517) の $D_0$ と第74章までに固定した定数による。$P$ を増やしてもよい。特に第75章の $C_0$ を先に固定する必要はない。

### 窓と条件

$M=\lceil C_5 Lm\rceil$ から $2M$ の窓で残る桁が密度 $\ge\delta/4$ となるものを $t\gg_\delta N/M$ 個採る。$C_5$ を十分大きく、その後 $c_1$ を十分小さくする。第75章の $I$ をこの一窓内の自由桁とする。$\lambda'$ で
$$
 H_I(r)=H_I+\langle z_I/r\rangle,\qquad
 \sum_{p\in\mathcal P,\ p\nmid r}\frac1p
 \sum_{b\bmod p} K_{H_I(r),\lambda'}(bz_I/p)\ll L .
 \tag{595}
$$
実際、 (588) の条件を $E_I$ と $D_I\equiv0\bmod r$ の両方にする。この確率は $P_{\lambda'}(H_I(r))\ge P_{\lambda'}(H_I)/r\gg\kappa/r$。$D_I=0$ の寄与は偶奇の議論から $\ll e^{2m}r\kappa^{-1}e^{-c_\delta M}=O(1)$。それ以外は個数が $\le(\log |D_I|)/m$ で、条件つきの $\log(1+|D_I|)$ の平均は $O(M+\log r+\log(1/\kappa))=O(M)$ 以下。これで (595) が出る。群 $H_I$ と $\langle z_I/r\rangle$ が重なっても平均が Haar 測度になることは変わらない。

### 二乗和で分ける

(594) の差の項は
$$
 u=h+(w/r+b/p)z,\qquad h\in H,\quad w\bmod r,\quad 0\ne b\bmod p
$$
における積分と和。$l\le\Delta |[u]|^2<l+1$ で層に分ける。$g_\lambda(u)\le e^{-8l}g_{\lambda'}(u)$。少なくとも半数の窓で $|[u_I]|^2\le v=2(l+1)/(t\Delta)$ が成り立つから、その条件を満たす項の窓平均の 2 倍を使う。各窓で
$$
 B_p(v)=\{b\bmod p:\ \exists h'\in H_I(r),\
                         |[h'+bz_I/p]|^2\le v\}
$$
とする。(586),(595) から
$$
 \sum_{p\in\mathcal P,\ p\nmid r}\frac{|B_p(v)|}p
 \ll L e^{2\pi^2\lambda'v}.
 \tag{596}
$$
固定した $b$ で元の $h,w$ を全て足した重みは
$F_{\lambda'}(r) K_{H+\langle z/r\rangle,\lambda'}(bz/p)\le F_{\lambda'}(r)$。

$v>1$ では (596) をそのまま使う。$c_1$ を小さく選べば $t\Delta$ は必要なだけ大きいので $2\pi^2\lambda'v\le l+1$。従って層の寄与は $\ll e^{-7l} L\sqrt v\,F_{\lambda'}(r)$ 以下。

$v\le1$ で $|B_p(1)|<p$ のときは $B_p(v)$ について (520) と同じ Cauchy–Davenport の不等式を使う。$0\in B_p(v)$、$b=0$ を数えなくてよいので $|B_p(v)|-1\le 2\sqrt v(|B_p(1)|-1)$。 (596) を $v=1$ に使い、層の寄与は $\ll e^{-8l}L\sqrt v\, F_{\lambda'}(r)$。以上は $l$ で足すと (594) の第一項以下。

### $|B_p(1)|=p$ となる場合

この場合の $v\le1$ の寄与を処理する。$h\in H$ は $h_0+s$、$h_0\in H_0,\ |s|\le kR'$ で書ける。$q=pr$、$a/q=w/r+b/p$ と書き、窓で $|[u_I]|\le1$ が実現する分子 $a$ を集める。固定した $h_0$ から来るもの全てで
$$
 |[(h_0)_I+az_I/q]|\le1+kR' .
$$
よって一つとの差を取ると第59章の集合 $A_{I'}(q,T)$ に入る。$I'$ は窓を下に移した桁の集合、$T=4(1+kR')^2\ll_{B,C_*}\log N$。移動に伴う $2^{\min U}$ の乗算は分子の置換である。従って分子の数は $W|A_{I'}(pr,T)|$ 以下。分子ごとの積分は 1 以下。$|B_p(1)|=p$ なら $v=1$ で少なくとも $p$ 通りの分子があるので、$|A_{I'}(pr,T)|\ge p/W$。

今 $M'=|U|$ として (484) をこの $I'$ に使う。$\log_2(pr)\le M'$ は $C_5$ を大きくすればよい。ある $c>0,C_6$ について
$$
 \begin{split}
 1_{\{|B_p(1)|=p\}} W |A_{I'}(pr,T)|
 &\le W^{1+c}e^{-cm}|A_{I'}(pr,T)|^{1+c}\\
 &\ll N^{C_6}e^{-cm}\,\frac1{M'}
 \sum_{\substack{1\le s<M'\\ |I'_s|\ge cM'}}G_{I'_s,1}(pr).
 \end{split}
 \tag{597}
$$
ここでの $G$ は (511) の元の量。(484) と (512) の $e^{O(T)}$ を $N^{C_6}$ に含めた。 (523) をこのまま使うと $1/p$ での和と $r$ での平均を取った右辺は $\ll N^{C_6+1}e^{-cm}$。そのための $C_5$ は (523) の $\eta$ に合わせる。$P$ を十分大きく取れば $\ll\kappa N^{-2}$。$e^{-8l}$ を付けて層を足してもこの上界である。これで (594) を得た。$\square$

第65章と違って (594) では $Lm\le c_1N\Delta$ とした。これにより $v>1$ で (596) を使えた。二倍写像が全射と限らない群にも適用できる理由である。


## 76.2　定理

$D,\epsilon,B,\delta>0$ と正整数 $d$ を固定する。観測 $Ab$ は (576) のもの。$|J|\ge\delta N$、$\#\operatorname{im}A\le N^B$。第74章の追加の桁と射影による記録を $t$ とする。

**定理76.** ある $\alpha_0,C_7>0$ がある。$N$ が十分大きいとき、奇素数の集合 $\mathcal E$ を $\prod_{p\in\mathcal E}p\le N^{C_7}$ となるよう選べて、総確率 $O(N^{-D})$ 以下の記録を除く全ての $t$ で以下が成立する。$0<\alpha\le\alpha_0,\ y=e^{\alpha N}$。各奇素数 $p\le y,\ p\notin\mathcal E$ で任意の禁止剰余 $R_p$ を $|R_p|\le d$ としてよい。$V_\mathcal E=\prod_{3\le p\le y,\ p\notin\mathcal E}(1-|R_p|/p)$ とすると
$$
 \left|\Pr(x\bmod p\notin R_p\quad
   \forall\, 3\le p\le y,\ p\notin\mathcal E\mid t)-V_\mathcal E\right|
 \le\epsilon V_\mathcal E .
 \tag{598}
$$
積と条件は素数について取る。禁止剰余は記録 $t$ で変えてよい。例外集合と捨てる記録は全ての $\alpha,R_p$ に共通。元の $Ab$ の観測だけに戻せば、任意の値 $a$ について
$$
 \begin{split}
 &\left|\Pr(Ab=a,\ \text{全通過})-V_\mathcal E\Pr(Ab=a)\right|
 \le\epsilon V_\mathcal E\Pr(Ab=a)+e_a,\\
 &\hspace{20mm}e_a\ge0,\qquad\sum_a e_a\ll N^{-D}.
 \end{split}
 \tag{599}
$$
このとき禁止剰余は $a$ と各素数で決める。(599) は (598) を平均し、捨てる記録の確率を $e_a$ に置けばよい。

### 証明

(530) の段を二群に分ける。一群目の段を $m_i=2^{-i}\log y,\ i=1,2,\ldots$ とし、$m_i\ge P\log N$ まで使う。$P$ は (594) を適用できる大きさに後で固定する。各段は $e^{m_i}<p\le e^{2m_i}$。残りの上端 $y_0$ は $\le N^{2P}$ である。一群目がなければ $y_0=y$。二群目は $2^{-i}\log y_0,\ i=1,2,\ldots$ で改めて段を作り、最後に有界個の小素数を残す。各群の $i$ ごとに (530) の $K_i=2s(i+1)$ を使う。素数は $\mathcal E$ を取り除いたものに限る。$V_\mathcal E=0$ なら自明なので以下これを除く。

(530) の定数係数の誤差は $s$ を固定して十分小さくできる。非定数係数は (584) によって
$$
 C\sum_{q>1}\frac{A_d^{\omega(q)}}q
       \sum_{u\bmod q}^{*}K_{H,\lambda_0}(uz/q)
 \tag{600}
$$
以下。分母は各段の素数を $\le K_i+1$ 個しか使わない平方自由な積である。第66章と同じように法 $R$ を発生させる。$B_i=\max(K_i+1,B_*)$ で、$B_*$ は十分大きい固定値。有界個の小素数は全て入れ、段ごとに各素数を独立に確率 $2A_d/p$ で入れた後に個数 $\le B_i$ の条件を付ける。段は独立。(525) の二つの不等式が使える。$D_0$ が定まり、(594) の $P$ が固定できる。

二群目と小素数からの積を $R_0$ とする。$\sum_{j\ge1}B_j2^{-j}\ll_s1$ なので $\log R_0\le C_8\log y_0+O(1)$。よって $\log R_0\le C_0\log N$ となる固定 $C_0$ を選べる。ここで初めて第75章を $C_0,\ D_0,\ \lambda=\lambda_0/2$ で使い、$\mathcal E$ を選ぶ。$C_0$ は除く前の素数で上から決めてある。分数を既約化し (525) の上界と (589),(583) を使うと
$$
 \mathbb E F_{\lambda_0/2}^\circ(R_0)\le\kappa N^{-1/2+o(1)} .
 \tag{601}
$$

一群目を小さい素数の側から加える。段 $i$ で個数の上限を $0,1,\ldots,B_i$ と増やし、一回に $\Delta_i=c_3/(B_i(i+1)^2)$ だけ強さを増やす。$c_3$ は $\sum_iB_i\Delta_i\le\lambda_0/2$ とする。各段階で直前の $r$ は $\log r\le L_i m_i,\ L_i=C_9(i+1)$ と (517) を満たす。$R_0$ の上界もここに含められる。$L_i m_i\le c_1N\Delta_i$ は $\alpha_0$ を十分小さくすれば全ての $i$ で成立する。

$U$ をその時点での $\mathbb E F_\lambda^\circ(r)/\kappa$ と書く。(528) は両辺の第一項から同じ定数項を除く形でも成立する。実際、分母 1 だけを最初から省いて同じ数え方をし、強さを弱めるときも $F^\circ$ の各項が増える。(594),(583) から
$$
 U_{\rm new}\le U_{\rm old}
   +C L_i\sqrt{\frac{L_i m_i}{N\Delta_i}}\,(U_{\rm old}+1)
   +O(N^{-2}).
$$
係数を全回で足すと $\ll_s\sqrt\alpha\sum_{i\ge1}(i+1)^4 2^{-i/2}\ll_s\sqrt\alpha$。回数は $O_s((\log N)^2)$。(601) から始めて最後の強さを $\lambda_0$ に上げると
$$
 \mathbb E F_{\lambda_0}^\circ(R)\ll \kappa(\sqrt\alpha+N^{-1/3}).
 \tag{602}
$$
一方 (525) の下界と (583) により (600) はこの左辺の $O(1/\kappa)$ 倍以下。従って $s$ の後で $\alpha_0$ を小さくすれば (598) が成立する。$\square$

(598) の例外素数をなくすことは一般にはできない。例えば観測が $x\bmod 3$ 自身なら 3 の通過確率は条件に応じて 0 または 1 となる。第73章のように観測自体が偏っていても、この証明に現れる例外素数の**積の対数**は $O(\log N)$ に収まる。
