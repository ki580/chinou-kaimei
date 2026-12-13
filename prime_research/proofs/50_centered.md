# 50　薄い二つの集合でも大きい素因数を一斉に抑える

第48.11節の平方根の制限を取り除く。ここで得る二つの補題は素数分布についての深い入力を要しない。素数の有限な集合を $\mathcal B$、整数 $n$ に対して
$$
       K_{\mathcal B}(n)=\prod_{p\in\mathcal B}K_p(n),\qquad
       K_p(n)=\frac{\mathbf1_{p\nmid n}}{1-1/p}
$$
と書く。この章では、両端を選別しても小素因数の効果がどこまでしか増幅できないかを示す。次章ではこの積と本物の素数をつなぐ。

## 50.1　結果

$L=\log X,\ \ell=\log L$ とし、$I,J$ は長さ $X^\theta$ 以上の整数区間とする。$\theta>0$ は固定。独立な $x,y$ の確率質量 $f_x,g_y$ に
$$
     \max_{x\in I}|I|f_x,\ \max_{y\in J}|J|g_y\ \le e^U,\qquad
                        \ell\le U=o(L)                               \tag{418}
$$
を仮定する。$I,J$ の外ではそれぞれ零。$D=\exp(100U)$ とする。100 は任意の固定正数でもよい。

**定理 50a。** 任意の固定 $\eta>0$、$z=U^{1+\eta}$ に対して
$$
 \begin{split}
       \sup_{\mathcal B\subset(z,D]}
                  \mathbb E_{f,g} K_{\mathcal B}(x+y)&\le 1+o(1),\\
       \sup_{\mathcal B\subset[2,D]}
                  \mathbb E_{f,g} K_{\mathcal B}(x+y)
                     &\le(e^\gamma+o(1))\log U.                    \tag{419}
 \end{split}
$$
二行目は $p\le z$ を最大値で抑えて一行目を使い、最後に $\eta\downarrow0$ として従う。これらは上界であり、例えば $f,g$ をともに同じ一つの大きい素数の倍数に集中させることもできるので、一行目に一律の下界はない。

**発想。** 例えば一つの $p$ で二つの集団の剰余が同じ点に集中していれば、$p$ による衝突確率は極端に高くなる。これを全て数えてから包除をすると、異常に大きな項が現れる。そこで $y$ を与えるごとに、少数の素数を篩から外す。外す素数を選ぶ規則は固定する必要がない。残る素数については、一つ、二つ、三つと同時に観測したときの**各座標で平均を引いた積**の合計を抑える。まず $x$ の選別で生み得る相関を一様な $y$ に対して抑え、次に相異なる素因数を持つ相関が一斉に大きくなる $y$ を除く。二つの段階にそれぞれ約 $U$ 桁の合同式を使う。第48.11節で必要だった二つの次数の積の費用が消える。

## 50.2　中心を引いた積が作れる相関の総量

平方自由な $d$、$p\mid d$ が全て $>z$ の場合に
$$
       Z_p(n)=\mathbf1_{p\mid n}-1/p,\qquad
       B_d(y)=\mathbb E_f\prod_{p\mid d} Z_p(x+y),\qquad B_1=1
$$
と置く。$B_d$ は $d$ 周期である。固定定数 $A_0>0$ と
$\log z\le v\le A_0 U$ に対し $\mathcal D_v$ は上のような $d$ のうち $e^v\le d<e^{2v}$ にある任意の集合。$\mathbb E_{b(d)}$ は完全剰余での一様平均とする。ある $c=c(\eta)>0$ に対し
$$
       \sum_{d\in\mathcal D_v}\mathbb E_{b(d)}|B_d(b)|
                              \le e^{-cv}.                           \tag{420}
$$
$A_0$ は $c$ に応じて大きく取れる。

**証明。** $\epsilon_d(b)$ を $B_d(b)$ の符号とする。独立な完全剰余上の関数
$$
     H_d(a)=\mathbb E_{b(d)} \epsilon_d(b)
                        \prod_{p\mid d}(p\mathbf1_{p\mid a+b}-1)
$$
を作る。中国剰余定理より $H_d$ は $a$ のうち任意の一座標 $p\mid d$ だけで平均しても零。かつ $|H_d|\le 2^{\omega(d)}$ である。$\omega(d)$ は異なる素因数の個数。(420) 左辺は $\mathbb E_f H(x)$、ただし
$$
             H(x)=\sum_{d\in\mathcal D_v} H_d(x)/d .
$$
$0<\alpha<\eta/(4(1+\eta))$ とし、$m=\lceil 10U/(\alpha v)\rceil$ を取る。$mv=O_{\eta,A_0}(U)=o(L)$。

$H^{2m}$ を一様な $I$ で平均する。各項を完全剰余平均に移す際、周期は $\le e^{4mv}$、係数絶対値と関数の最大値を掛けて全項で足しても $\le e^{O(mv)}$。ゆえに誤差は $X^{-\theta+o(1)}$。完全剰余平均で消えない項 $d_1,\ldots,d_{2m}$ では、使う各 $p$ が少なくとも二つの $d_i$ に現れる。各 $1/d$ から $e^{-\alpha v}$ を出し、剰余の条件以外の制約を外して
$$
 \begin{split}
  \mathbb E_{x\in I} H(x)^{2m}
   &\le e^{-2m\alpha v}
        \prod_{p>z}\left(1+\sum_{j=2}^{2m}
                    \binom{2m}j(2p^{-1+\alpha})^j\right)
                      +X^{-\theta+o(1)}\\
   &\le e^{-2m\alpha v}\exp(O(m^2z^{-1+2\alpha}))+X^{-\theta+o(1)} .
 \end{split}
$$
実際 $m z^{-1+\alpha}=o(1)$、$m z^{-1+2\alpha}=o(1)$。素数の和を全整数の和にしてよい。$f$ で平均する損は (418) と Hölder から $e^{U/(2m)}$ で済む。$2m$ 乗根を取ると $e^{-\alpha v/2}$ 以下、すなわち (420) を得る。$\square$

## 50.3　少数の素数を取り除く

$\mathcal D_v$ は第50.2節の集合とし、$a=\lceil100U/(cv)\rceil$ と置く。$d_1,\ldots,d_a\in\mathcal D_v$ が二つずつ互いに素なら、積の周期は $\le e^{2av}=X^{o(1)}$。非負性と中国剰余定理で
$$
  \mathbb E_{y\in J}
     \sum_{\substack{d_1,\ldots,d_a\in\mathcal D_v\\
                     (d_i,d_j)=1\ (i<j)}}
          \prod_i |B_{d_i}(y)|
      \le (1+o(1))
              \left(\sum_{d\in\mathcal D_v}
                       \mathbb E_{b(d)}|B_d(b)|\right)^a
      \le (1+o(1))e^{-cva}.                                          \tag{421}
$$
従って $g$ での確率 $O(e^{-49U})$ の例外を除き、和の値は $e^{-cva/2}$ 以下である。

その $y$ では、いくつかの $d$ を $a$ 個未満選び、それらに現れる素因数を全て除けば、残る $d$ について
$$
                         \sum |B_d(y)|\le e^{-cv/2}.                 \tag{422}
$$
もしそのようにできなければ、既に選んだ $d_i$ と互いに素な $d$ だけにしても、毎回使える重みの和が $e^{-cv/2}$ を越える。順番に $a$ 回選ぶと (421) の中の和が $e^{-cva/2}$ を越えることになり矛盾する。

$v=2^j\log z,\ j\ge0$ で $v\le A_0 U$ の全群に使う。各群で除く素数は $\le2av/\log z=O_{\eta,A_0}(U/\log z)$ 個、群数は $O(\log U)$。従って合併 $\mathcal E_y$ は $O_{\eta,A_0}(U)$ 個以下。$g$ の例外は $O(e^{-48U})$ である。残る素因数だけからなる $d$ には群ごとに (422) が成り立つ。とくに固定 $C>1$ に対して
$$
   \sum_{\substack{1<d\le e^{A_0 U}\\d\ {\rm squarefree}\\
               p\mid d\ \Rightarrow\ p>z,\ p\notin\mathcal E_y}}
        C^{\omega(d)} |B_d(y)|=o(1) .                                \tag{423}
$$
実際 $\omega(d)\le 2v/\log z$ である。除いた素数からは $K_p$ の最大値で合わせても $\exp(O_{\eta,A_0}(U/z))=1+o(1)$ 倍しか出ない。


## 50.4　積の上界を有限の次数で作る

$\mathcal B\subset(z,D]$ から $\mathcal E_y$ を除く。$V=\log D=100U,\ v_j=V/2^j,\ j=0,1,\ldots$ として
$$
      \mathcal B_j=\{p\text{ が残る}:\ v_j/2<\log p\le v_j\},
      \quad w_j(n)=\sum_{p\in\mathcal B_j}\mathbf1_{p\mid n}.
$$
各群で $\lambda_j=\sum_{p\in\mathcal B_j}1/p$、$M_j=\prod_{p\in\mathcal B_j}(1-1/p)^{-1}$ は絶対定数以下である。$N$ を大きい固定整数として $r_j=2(N+j)$。包除から
$$
  0\le K_{\mathcal B_j}(n)
       \le M_j\sum_{s=0}^{r_j}(-1)^s\binom{w_j(n)}s=:G_j(n).
$$
$G_j$ を各 $Z_p(n)$ を変数とする多重線形多項式に展開する。定数項 $a_{j,0}$ は完全剰余平均だから
$$
      1\le a_{j,0}\le 1+M_j\lambda_j^{r_j+1}/(r_j+1)! .
$$
他の各係数は絶対値が $M_j e^{\lambda_j}\ll1$ 以下である。これは選んだ素数以外から出る定数項が各々 $1/p$ であるためである。空の群は恒等的に 1 とする。$N$ を十分大きく取ることで $\prod_j a_{j,0}\le1+\epsilon$ とできる。$\prod_j G_j$ の各非定数項で使う素数の積は、その対数が
$$
                \le\sum_{j\ge0} r_j v_j \le A_0 U
$$
となる。ここで $A_0$ を $N$ に応じた固定定数とする。その係数の絶対値は $\le(1+\epsilon) C^{\omega(d)}$ である。よってこの積を $x+y$ に適用して $f$ で平均すれば、(423) により上界は $1+\epsilon+o(1)$。除いた素数の費用を掛け、例外の $y$ では積全体を $O(\log D)$ で抑えてから $g$ で平均する。$\epsilon$ は任意なので (419) を得る。$\square$

**この結論の意味。** $y$ の例外集合は、$f$ を先に一つ決めれば、全ての $\mathcal B$ に共通に取れる。しかも $y$ の側での選別の損は (421) にだけ使っている。したがって $y$ が手元の値に応じて任意の素数の組を検査する場合にも、同じく (419) の上界が成り立つ。$x$ を見てから検査対象を決めることは許していない。
