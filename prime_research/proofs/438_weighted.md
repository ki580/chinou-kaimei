# 438　各目盛の回数を固定した確率の上界

第433章 (1979) の一般の集合 $\mathcal Y$ を使う。固定 $\delta>0$ について $q_p=p-1\ge\delta T$ の法を集めたものを $\mathcal Q$ とし、$d=|\mathcal Q|$。全ての法 $p\in\mathcal Q$ の目盛 $a$ に正整数 $n_{pa}$ を指定し、$\sum_a n_{pa}=T$ とする。独立復元抽出の配列でこの出現数行列が得られる確率を $\mathcal P(n)$ と書く。

重み $w_p(a)$ に固定 $1/B\le w_p(a)\le B$ を仮定し、
$$
    W(y)=\prod_{p\in\mathcal Q} w_p(y\bmod p),\qquad
                    \mathbb E_{y\in\mathcal Y} W(y)\le e^{o(K)}
                                                               \tag{1992}
$$
とする。期待値は候補集合での一様平均。

**補題438。** (1992) の下で一様に
$$
 \mathcal P(n)\ \le\
  \exp(o(KT))\,e^{-dT}
     \prod_{p\in\mathcal Q}\prod_a
          \frac{1}{n_{pa}!}
               \left(\frac{n_{pa}}{w_p(a)}\right)^{n_{pa}} .
                                                               \tag{1993}
$$

## 438.1　過去の行に応じた重み

$\mathcal P(n)>0$ とする。正しい配列 $Y$ に一様な分布を入れ、各行 $i$ を独立一様な時刻 $U_i\in[0,1]$ に公開する。全時刻はあらかじめ見える。公開直前に残っている $a$ の数を $b_{pa}$ として
$$
          V_i(y)=W(y)\prod_{p\in\mathcal Q}
                    \frac{b_{p,y\bmod p}}{n_{p,y\bmod p}},
                  \qquad M_i=\mathbb E_{y\in\mathcal Y}V_i(y).
$$
これは公開済みの情報だけで計算でき、$V_i(Y_i)>0$。配列のエントロピー連鎖律で次の一行の条件付き分布を、重み $V_i$ に比例する分布と比較する。相対エントロピーの非負性から
$$
            \log\mathcal P(n)
                \le\sum_i\mathbb E\{\log M_i-\log V_i(Y_i)\}.     \tag{1994}
$$
実際、配列のエントロピーは $T\log N+\log\mathcal P(n)$。全ての公開順について
$$
      \prod_i V_i(Y_i)
             =\prod_{p,a} w_p(a)^{n_{pa}}\frac{n_{pa}!}{n_{pa}^{n_{pa}}}.
                                                               \tag{1995}
$$
各目盛では出現するたびに、その残数が 1 ずつ減るからである。

## 438.2　同じ行が何法にも使われる効果

配列を固定し $U_i=u$ とする。各 $(p,a)$ について独立に、その目盛のある行の一つ $j(p,a)$ を $n_{pa}$ 通りから一様に選んでおく。候補 $y$ に対し全ての $j(p,y\bmod p)$ がまだ公開されていない確率が、上記の $V_i(y)/W(y)$ を与える。$C(y)$ を、この $d$ 行のリストで、既出の行または $i$ と重なる回数とする。$z=(1-u)^{-1}$ として
$$
       \mathbb E_{U_{-i}} M_i
         =(1-u)^d\mathbb E_{y,j} W(y) z^{C(y)} .              \tag{1996}
$$

どの $j$ を固定しても、同じ法で各目盛に違う行が対応する。第425章 (1948), (1949) の証明がそのまま使える。すなわち、既に指定した行に一致する条件の確率は独立一様単元のもとで高々 $1/q_p$。高々 $2\lfloor\min(\theta/8,1/8)K\rfloor$ 個の座標を同時に指定する確率は、CRT と $N\gg H/L$ でその $O(L)$ 倍以下である。従って任意の固定 $A>1$ で、一様に $\mathbb E_{y,j} A^{C(y)}\le \exp(o_A(K))$。

$z\le Z$ を任意の固定上限とする。$r>1,\ r'=r/(r-1)$ として Hölder により
$$
 \mathbb E_{y,j}W(y)z^{C(y)}
 \le\big(B^{(r-1)d}\mathbb E_y W(y)\big)^{1/r}
       \big(\mathbb E_{y,j}(Z^{r'})^{C(y)}\big)^{1/r'} .
$$
$X\to\infty$ の後 $r\downarrow1$ とすると対数の上界は $o_Z(K)$。$z>Z$ では $C\le d$ と (1992) を使えば、対数の上界は $o(K)+d\log z$。後者の $d\log z$ の $u$ 積分は $d(1+\log Z)/Z$。$Z\to\infty$ とし、(1996) と Jensen により
$$
                   \mathbb E \log M_i\le -d+o(K).
$$
(1994), (1995) から (1993) が従う。$\square$

指定した目盛数 $n_{pa}$ が偏っていれば、$w_p=q_p n_{pa}/T$ と取りたくなる。しかしこの選択は (1992) を保証しない。第437章を使って一部だけを重みにし、残りを生起し得る行列の個数と一緒に評価する。
