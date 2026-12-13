# 91　任意に分けた桁の直積に対する篩

(673),(679) を仮定し、$C$ は任意の整数、$X=C+Y+Z$ とする。$Y\sim f,\ Z\sim g$ は独立。任意の定数 $m\ge1$ と $0<\epsilon<1/2$ を固定する。

**定理91.** $u=u(\delta)>0$ は定理90から取る。十分大きい定数 $P$、十分小さい固定 $\alpha>0$、$N$ が十分大きいとき
$$
 \mathcal P=\{p:N^P<p\le e^{\alpha N},\ p\text{ は素数}\},
 \qquad E_p\subset\mathbb Z/p\mathbb Z,\quad |E_p|=m_p\le m
$$
として、任意の選択について
$$
 \Pr(X\bmod p\notin E_p\quad(p\in\mathcal P))
 \le(1+\epsilon)\prod_{p\in\mathcal P}(1-m_p/p).
 \tag{688}
$$
より強く、補題89bで $f$ を分けた各 $f'$ で、$W$ の素因数を $\mathcal P$ から除いた $\mathcal P'$ について、$Y\sim f'$ とすれば
$$
 \Pr(X\bmod p\notin E_p\quad(p\in\mathcal P'))
 =(1+\Delta)\prod_{p\in\mathcal P'}(1-m_p/p),\qquad |\Delta|\le\epsilon/2.
 \tag{689}
$$
ここで $W$ は選別された部分に依存する。$W$ の素因数について特別な仮定がないので (688) に対する下界は主張しない。

### 証明

$B>2m+5,\ A=\max(1,m)$ として定理90を使う。$p\in\mathcal P'$ を
$$
 \alpha N/2^{i+1}<\log p\le\alpha N/2^i,\qquad i=0,1,\dots
$$
で組に分ける。組数は $O(\log N)$。各組の $\sum m_p/p$ は Mertens により $K_m$ 以下、$V_i=\prod_{\rm 組}(1-m_p/p)\ge e^{-2K_m}$ である。$D_p(x)=1_{\{x\bmod p\in E_p\}}$、$U_i,L_i$ を $\prod_{\rm 組}(1-D_p(x))$ の展開をそれぞれ次数 $2(s+i),\ 2(s+i)+1$ までで打ち切ったものとする。Bonferroni の不等式と積の差の展開から
$$
 \prod_i U_i-\sum_i (U_i-L_i)\prod_{j\ne i}U_j
 \le 1_{\rm 通過}\le\prod_i U_i.
 \tag{690}
$$
$U_i$ は非負で、$U_i-L_i$ は次数 $2(s+i)+1$ の項の総和。定数 $s$ を十分大きく、次に $\alpha$ を十分小さく取り
$$
 \sum_{i\ge0}\frac{e^{2K_m}K_m^{2(s+i)+1}}{(2(s+i)+1)!}
 <\epsilon/20,\qquad
 \alpha\sum_{i\ge0}\frac{2(s+i)+1}{2^i}\le\tau/2 .
$$
各 $D_p$ を平均値 $m_p/p$ に置換したとき、両辺は $\prod V_i$ の相対誤差 $\epsilon/4$ 以内にある。実際 $U_i-L_i$ の置換値は上の階乗を含む項の $e^{-2K_m}$ 倍以下で、$V_i$ も置換後の $L_i,U_i$ に挟まれる。

各項の Fourier 展開を取る。$D_p(C+y+z)$ は全係数の絶対値が $\le m_p/p$。異なる素数の積では、各周波数に対応する各素数の分子は中国剰余定理で一意に決まる。定数項は上の置換値である。既約分母 $d>1$ は $d\le e^{\tau N/2}$ を満たし、全素因数が $\mathcal P'$ に入る。(690) の両端の各 $a/d$ の係数の絶対値は、分子 0 となる余分の素因数を全て許して
$$
 \ll (1+\log N)\frac{m^{\omega(d)}}d
       \prod_{p\in\mathcal P'}(1+m/p)
 \ll_m N^{m+1}\frac{m^{\omega(d)}}d .
$$
従って定理90により非定数項からの期待値への寄与は $O_m(N^{m+1-B})$。$\prod V_i\gg_{m,\alpha} N^{-m}$ なので (689) を得る。

$W$ を割る素数は $\log W=O(N)$ より $\sum_{p\mid W,\ p>N^P}1/p=O(N^{1-P})$。これらの通過条件を無視すると、主項の積は $1+o(1)$ 倍しか大きくならない。混合を元に戻し、残りの質量 $\le e^{-uN}$ を足して (688) が出る。$\square$

### 同時に素数となる確率

$X\ge2^N$ とし、$0=h_0<h_1<\dots<h_r$ は $\log(1+h_r)\le N^{A_1}$ を満たす任意の整数列とする。$r\ge0,\ A_1\ge1$ は固定。すると
$$
 \boxed{\quad\Pr(X+h_j\ {\rm 全て素数},\ 0\le j\le r)
       \ll_{\delta,r,A_1}(\log N/N)^{r+1}.\quad}
 \tag{691}
$$
(688) で $m=r+1,\ \epsilon=1/4,\ P>A_1+3,\ \alpha<\log2$ として、$-h_j$ を禁止剰余とする。素数なら必ず通過する。重なりは差の積を割る素数に限られ、そのうち $N^P$ より上の逆数和は $O_r(N^{A_1-P})$ である。Mertens により結論が従う。

### 長方形の意味

$N$ 桁のビット列からいくつかを固定し、残りを $I_1,I_2$ に分ける。両側で別々に任意の集合 $C_1,C_2$ を取り、一様に選ぶ。$C_i$ の相対密度が各々 $\ge e^{-uN}$ なら (691) が成立する。片側では桁の配置や選別方法を何も制限していない。例えば一方が奇数番目だけ、他方が偶数番目だけの場合を含む。また選別に素数や素数間隔の全情報を使ってよい。ただし両側の選別の後の直積全体で結論が出る。
