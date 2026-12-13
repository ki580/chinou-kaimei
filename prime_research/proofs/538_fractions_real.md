# 538　実数として零となる分数和

[Bloom–Kuperberg](https://arxiv.org/abs/2312.09021v2) §4.1 Conjecture 1 に近づく。$Q\ge2,\ 1\le n\le Q$。$a_i,q_i$ は整数で $1\le q_i\le Q,\ 0<|a_i|\le n,\ (a_i,q_i)=1$。実数として
$$
 \sum_{i=1}^s a_i/q_i=0
$$
となり、空でない真部分和の零がないものの個数を $D_s$ とする。整数となる真部分和を許している。$H=Q/n$ と置くと
$$
 \boxed{\quad D_s\ll_{s,\epsilon} Q^\epsilon n^s H^{e_s},\qquad
 e_2=e_3=e_4=1,\quad e_5=3/2,\quad e_s=s/3\ (s\ge6).\quad}
 \tag{2297}
$$
とくに四項で $O_\epsilon(n^3 Q^{1+\epsilon})$。同論文の予想は奇数 $s$ に $e_s=1$ を要求し、$Q^\epsilon$ も対数の冪で置き換える。$s=5$ では予想と一般の解の数の中間まで達した。

## 538.1　円を直線に変えても成り立つ理由

$\alpha=a/q\ne0$ は実数で、$q\ge1$、$W(\alpha)=\min(H,|\alpha|^{-1})$ と置く。$q,|a|\le Q^B$、$B$ 固定で打ち切る。大きい分数の $W$ は 1 未満になり得る。この場合でも $\prod W(\alpha_i)/q_i$ を掛けた分割不能な零和は $\ll Q^\epsilon H^{e_s}$ である。実際、

1. 二項は $\sum_{q\le Q^B}\sum_{a\ne0}\min(H/q,1/|a|)^2\ll_B H\log(2Q)$。
2. 第531章の合成では $\beta=\alpha_i+\alpha_j$ を実数の和とする。異なる解同士の実数としての間隔は同じ下界を持ち、弧が長さ $O(1/W)$ の区間になる。$\min(U,V)\ll W(\beta)$ も保つ。合成で $B$ が定数倍になってもよい。
3. 第530章の (2280) に分子をそのまま使う。$N_i\asymp q_i/W_i\ge1$、高さは $\ll HN$。これで四項の $e_4=1$ となる。
4. 第532章は整数となる必要条件を使うので依然として有効。$w_i<0$ は上界を悪化させない。$H=1$ も含めるため対数は底 $Q$ とし、$\theta=\log_Q H$ とする。第533章で大きな共有の閾値を $2\theta/3$ とし、正規化する数を $\max(\theta,v_i)$ とすれば、各点の上界は $\theta/3$ になる。$\theta=0$ のときは直接 $(r_i-l_i-n_i)_+=0$。二倍区間は $O_B(\log(2Q))$ 個で済む。

各元の分数は $W(\alpha_i)/q_i=\min(H/q_i,1/|a_i|)\ge1/n$ なので (2297) が従う。$\square$

## 538.2　主項になる部分

真部分和条件を外した実零和の個数を $C_s$ とする。$k\ge2$ 固定に対し
$$
 \begin{aligned}
 C_{2k}&=\mu_{2k} C_2^k+O_{k,\epsilon}(Q^\epsilon n^{2k}H^{k-1}),\\
 C_{2k+1}&=\binom{2k+1}3\mu_{2k-2} C_3 C_2^{k-1}
                  +O_{k,\epsilon}(Q^\epsilon n^{2k+1}H^{k-1/2}).
 \end{aligned}\tag{2298}
$$
$C_2=2\sum_{q\le Q}\sum_{1\le a\le n}1_{(a,q)=1}$、三項には分割可能な解がない。実数和の通常のモーメントと同じ形式的分割公式を使う。すなわち $C_0=1$ として $\log\sum_s C_s u^s/s!$ の係数は第514章の $c$ で与えられる。第534章の非零の和を固定した二点の証明は直線でも同じである。実際 $\min(U,V)\ll W(\gamma)\le\operatorname{den}(\gamma)$、さらに (2282) の右辺第一項を展開した $UV/(A^2bc)$ も有界である。任意の和を固定した $m$ 点には Cauchy–Schwarz と第532章を使える。このため (2297) の上界は $|c|$ を掛けて分割可能な解を含めても有効である。分割公式を戻せば (2298) となる。

$H\ge Q^\xi$（$\xi>0$ 固定）では $C_2\gg nQ,\ C_3\gg n^2 Q$ なので右辺は漸近式である。前者は $\sum_{a\le n}\varphi(a)/a\gg n$ と約数和の誤差でよい。後者は $n\ge2$ なら、奇数 $q\le Q$ で $1\le a,b\le n/2$ が共に $q$ と互いに素である組を取り $-(a+b)/q$ を約分する。Cauchy–Schwarz と前者と同じ奇数 $q$ での評価で十分である。$n=1$ なら $1/(2d)+1/(2d)-1/d=0$ が使える。$C_3$ の明示的評価は別の問題として残る。
