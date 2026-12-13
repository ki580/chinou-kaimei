# 511　分母の分割に残る余裕

## 511.1　有限の分数和

$H\ge2$、$s\ge2$ は固定、$B>0$ は固定。$\alpha_i=a_i/q_i\in\mathbb Q/\mathbb Z$ は零でない既約分数で、代表は $(-1/2,1/2]$。以下 $q_i$ は平方因子を持たず、$Q=[q_1,\ldots,q_s]\le H^B$。$[\,]$ は最小公倍数。和が零とは $\bmod 1$ で零のこと。重みを
$$
 W(\alpha)=\min(H,\|\alpha\|^{-1}),\qquad
 T_s=\sum_{\sum_i\alpha_i=0}\prod_i\frac{W(\alpha_i)}{q_i}
 \tag{2228}
$$
とする。空でない真部分集合で和が零になることがない関係を**分割不能**とし、これに限った和を $T_s^*$ と書く。次を示す。
$$
 \begin{split}
 T_s&\ll_{\epsilon,s,B} H^{\lfloor s/2\rfloor+\epsilon},\\
 T_s^*&\ll_{s,B} H^{\lfloor s/2\rfloor-\delta}
                           \quad(s\ge4)
 \end{split}\tag{2229}
$$
ここで $\delta=\delta(s,B)>0$。$\epsilon>0$ は任意。第1行は既存の評価である。この範囲なら約数の個数に $H^{o(1)}$ を使えるので、必要な部分を再度示す。全ての比較で $s,B$ は固定する。

各素数 $p\mid Q$ を、$p\mid q_i$ となる添字集合 $e$ で分類し、その積を $g_e$ と書く。$|e|=1$ は、和が整数で各分数が既約なので現れない。$g_e$ は互いに素。$g_e$ と $W(\alpha_i)$ を二倍区間に分け、左端をそれぞれ $G_e$、$W_i$ とする。$Q_i=\prod_{e\ni i}G_e\asymp q_i$。指数を
$$
 x_e=\log_H G_e,\quad w_i=\log_H W_i,\quad
 v_i=\sum_{e\ni i}x_e,\quad z_{ij}=\sum_{e\supseteq\{i,j\}}x_e
 \tag{2230}
$$
と書く。分割数は $(\log(2H))^{O_s(1)}$ である。空でない区画なら $|a_i|\ll Q_i/W_i$、$W_i\ll Q_i$。指数の極限では $0\le w_i\le1,\ v_i\ge w_i$。重みは $O_s(\prod W_i/Q_i)$ である。

## 511.2　任意の分割での評価

添字を $X,Y$ に分割する。空集合もよい。それぞれに順序を置き、次の和を定義する。
$$
 \begin{split}
 m_i&=\sum_{\substack{e\subseteq X\\\max_X e=i}}x_e,\qquad
 h_i=\sum_{e\cap X=\{i\}} x_e \quad(i\in X),\\
 b_j&=\sum_{\substack{e\ni j\\e\cap Y\ \text{に }j\text{ より後の点あり}}}x_e
                                               \quad(j\in Y).
 \end{split}\tag{2231}
$$
この区画の (2228) への寄与は
$$
 \ll H^{\,F+o(1)},\qquad
 F=\sum_{i\in X}(m_i-h_i)_+ +\sum_{j\in Y}(w_j-b_j)_+ .
 \tag{2232}
$$

**証明。** まず $i\in X$ の分子 $a_i$ を固定し、$|e\cap X|\ne1$ の全ての $g_e$ を固定する。次に $X$ の順で $d_i=\prod_{e\cap X=\{i\}}g_e$ を決める。$e\subseteq X,\max_X e=i$ のとき、$g_e$ に関して和が零となる条件は
$$
     \sum_{l\in e} a_l(q_l/g_e)^{-1}=0\pmod {g_e}.
$$
全ての逆元が存在する。$l\ne i$ の分母は既知。$q_i/g_e$ の未知の部分は $d_i$ のみで、$a_i$ は可逆だから解があれば $d_i\bmod g_e$ は一意。中国剰余定理で法の積は $\asymp H^{m_i}$、$d_i\asymp H^{h_i}$。従って候補数は $O(1+H^{h_i-m_i})$。各 $d_i$ から各因子を取り出す費用は約数評価により $H^{o(1)}$。ここまでの $g_e$ の選択数は全て自由に取る場合から指数で $\sum_{i\in X}\min(m_i,h_i)$ を引いたものが上界となる。

最後に $j\in Y$ の分子をその順で決める。$j$ が $e\cap Y$ の最後の点なら上の合同式が $a_j\bmod g_e$ を決める。従って残りの候補は $O(1+H^{b_j-w_j})$ 個。重みを掛け、$\sum_{i\in X}m_i=\sum_{e\subseteq X}x_e$ と
$$
 \sum_{j\in Y}(v_j-b_j)=\sum_{e\not\subseteq X}x_e
$$
を使えば (2232) となる。$\square$

## 511.3　二つの基本的な上界

$X$ を空にし、$Y$ の順序を一様に選ぶ。$b_j$ は $0$ と $v_j$ の間で、各 $x_e$ は確率 $1-1/|e|$ で $b_j$ に加わる。$v_j>0$ なら
$$
 \mathbb E(w_j-b_j)_+
 \le w_j\sum_{e\ni j}\frac{x_e}{|e|v_j}+(w_j-v_j)_+
 \le w_j/2+O_s(1/\log H).
 \tag{2233}
$$
端の二点を結ぶ線分で凸関数を上から評価した。$v_j=0$ なら $w_j=O_s(1/\log H)$。ある順序でこの和の期待値以下になるので、偶数の第1行が得られる。

$s=2k+1$ なら $|Y|=k,\ |X|=k+1$ として
$\sum_{e\subseteq X}x_e+\sum_{e\subseteq Y}x_e$ を最小化する。各 $i\in X$ について、分割を $X\setminus\{i\},Y\cup\{i\}$ と交換して比較すると
$$
 h_i\ge\sum_{i\in e\subseteq X}x_e\ge m_i .
$$
従って $F\le k$ となる。これが Bloom–Kuperberg の分割法を使う箇所である。次章で、$F=k$ に近づくための条件を調べる。
