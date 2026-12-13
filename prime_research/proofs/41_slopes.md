# 41　公差を固定したときの素数相関

ここからの三章は第37章までの零点評価を使わずに読める。自然数の素数を $x,x+q,x+2q,\ldots$ の順に訪ねる。$q$ を先に決め、その中で $x$ を変えた分布を求める。$q$ の例外を許す。従来 Hardy–Littlewood 型予想のもとで論じられた問題の一部が、近年の Gowers 一様性の定理から直接扱える。公差 1 は範囲に入らない。

## 41.1　同時に検査できる傾き

$Q\to\infty,\ L=\log Q,\ \ell=\log L$ とする。定数 $A,B>0$、自然数 $r$ と $0<\epsilon<3/8$ を固定。$I\subset[1,2Q]$ と $J\subset[Q,2Q]$ はあらかじめ決めた、整数点数が各々 $Q^{5/8+\epsilon}$ 以上の区間。$I'$ は $I$ の任意の部分区間で、$q$ を見て決めてもよい。$\mathcal P(n)=\mathbf1_{\mathbb P}(n)\log n$ とおく。

主に使うのは $F_i(x,q)=x+t_i q$、$0\le t_i\le L^B$ が相異なる場合。少し広く、以下を満たす高々 $L^{O(1)}$ 個の組を先に用意してよい。隠れた指数も固定する。
$$
 F_i(x,q)=a_i x+c_i q+d_i,\qquad
  1\le a_i\le L^B,\quad 0\le c_i\le L^B,\quad
  0\le d_i\le Q L^B,\qquad
  a_i c_j-a_j c_i\ne0\quad(i\ne j).
 \tag{341}
$$
係数は整数で、一組は高々 $r$ 本、以下では本数を $r$ と書く。法 $m\le L^B$ と剰余 $b\bmod m$ を用いる。$\nu_p$ は $\prod_i F_i(x,q)=0\bmod p$ となる $x\bmod p$ の個数。例外の $q$ を除けば、次の積は収束する。
$$
 \mathcal D_q(\mathbf F;b,m)
 =\frac{\mathbf1_{(\prod_i F_i(b,q),m)=1}}m
       \prod_{p\mid m}(1-1/p)^{-r}
       \prod_{p\nmid m}(1-\nu_p/p)(1-1/p)^{-r}.
 \tag{342}
$$

**定理案 41a。** 第41.2節の外部定理の下で $J$ 内の高々 $O(|J|L^{-A})$ 個の $q$ を除き、全ての組、$m,b,I'$ について同時に
$$
 \frac1{|I|}\sum_{\substack{x\in I'\\x\equiv b\ (m)}}
              \prod_i\mathcal P(F_i(x,q))
      =\frac{|I'|}{|I|}\,\mathcal D_q(\mathbf F;b,m)+O(L^{-A}).
 \tag{343}
$$
右辺の誤差は $|I|$ を基準にする。$I=[1,2Q]$ として $I'=[1,q]$ を選べる。$J$ から素数の $q$ だけを取る場合も、同じ外部定理の $U^2$ 評価あるいは短区間素数定理から $|J|/L$ 個程度あるので、$A$ を大きく取ればよい。$A$ はいくら大きくてもよい**固定数**で、誤差定数は有効としない。

$F_i=x+t_iq$ のとき $d(q)=\varphi(q)/q$、
$$
  S_q(U)=\prod_{p\nmid q}
      \frac{1-\nu_p(U)/p}{(1-1/p)^{|U|}},
   \qquad \nu_p(U)=\#\{t\bmod p:t\in U\}
$$
と書く。$U=\{t_1,\ldots,t_r\}$ なら
$$
       \mathcal D_q(\mathbf F;0,1)=d(q)^{1-r} S_q(U).
 \tag{344}
$$
$p\mid q$ では一本分の禁止が全ての項に共通だからである。$S_q(\varnothing)=1$ とする。

## 41.2　解析的入力と二つの変数

使うのは J. Teräväinen, [Quantitative Gowers uniformity of the primes in intervals of length $X^{5/8+\varepsilon}$](https://arxiv.org/abs/2610.03707v2), Theorem 1.1 である。この版はプレプリントであり、本稿でその証明全体を再検証したわけではない。法 $q$ に関する Hardy–Littlewood 予想や、実例外零点の不存在は仮定しない。

$C_w(n)=\prod_{p\le w}\big((1-1/p)^{-1}\mathbf1_{p\nmid n}\big)$ と書く。区間 $E=(Y,Y+M]$ の正規化 $U^j(E)$ は零延長の整数上の Gowers ノルムを $\mathbf1_E$ の同じノルムで割ったもの。$j\ge2$ 固定、$Q^{1/2}\le Y\ll QL^{O(1)}$、$Y^{5/8+\epsilon/2}\le M\le Y$、$w=L^D$、$D$ 固定なら
$$
       \|\mathcal P-C_w\|_{U^j(E)}
           \ll L^{-D/2^{j+2}}+\exp(-L^{c})
 \tag{345}
$$
となる。ここで $c>0$ は必要なら小さくする。実際、引用定理は $\Lambda$ と Siegel 補正付き $C_w$ についてである。導手 $\le w$ の例外実零点に Siegel の定理を指数 $1/(2D)$ で使うと $1-\beta\gg_D L^{-1/2}$。補正の一様上界は $O_D((\log w)e^{-c_D\sqrt L})$。また指数 2 以上の素数冪が $O(\sqrt Y\log Y)$ 個しかない。立方体の一頂点をそこに制限し残りを自明評価すれば、その $U^j$ への寄与は $O(Y^{-c_j})$ である。

次の二段階のうち、まず $\mathcal P$ を $C_w$ に交換する。この段階では任意のあらかじめ決めた $|g(x)|\le1$ を両方の和に掛けてもよい。ただしその場合は $c_i\ne0$ を全ての $i$ に課す。任意の固定 $E_0>0$ に対し、$D$ を十分大きく選べば
$$
 \frac1{|J|}\sum_{q\in J}\ 
     \sup_{I'\subset I}
 \frac1{|I|}
 \left|\sum_{\substack{x\in I'\\x\equiv b\ (m)}}g(x)
      \left(\prod_i\mathcal P(F_i)-\prod_i C_w(F_i)\right)\right|
       \ll L^{-E_0}.
 \tag{346}
$$
$g=1$ では $c_i=0$ を許す。$g$ を $q$ ごとに選び直せるとは言っていない。

**証明。** 一つの組と $m,b$ を固定。$T>E_0+r+5$ とし、$x\le |I|L^{-T}$ は自明評価で外す。残りの $I$ と $J$ を
$$
     R=\left\lfloor \min(|I|,|J|)\,L^{-2T-B-3}\right\rfloor
$$
ずつに切る。短い端と $I'$ の端にまたがるブロックは自明評価してよい。全ブロックに対して、内側の和の絶対値を $q$ で足す。これで上限を同時に扱える。各ブロック内で絶対値を外すための $|u(q)|\le1$ を掛ける。

$x=x_0+s,\ q=q_0+t,\ 1\le s,t\le R$ と置く。$F_i=Y_i+a_i s+c_i t$ の後半は $[1,M]$ に入り、$M=\lceil 3RL^B\rceil$ とすれば $Y_i,M$ は (345) を満たす。$8M<N<16M$ を満たす素数を選ぶ。$\mathbb Z/N\mathbb Z$ に $s,t$ を移し、$u$ と $x$ 側の制限を零延長で置く。各 $F_i$ の関数は引数 $a_i s+c_i t$ の $[1,M]$ で与え、外を 0 にする。区間内の像が折り返すことはない。さらに区間に全頂点を持つ合同立方体は整数の立方体に一意に持ち上がる。二次元面の等式の両辺の差が $N$ 未満だからである。従って正規化された有限群 $U^j$ での誤差は (345) 以下。

積の差を一本ずつ展開する。注目する一本以外の $F_i$、$t$、$s$ の線形形式は、注目するものと非平行である。ただし $c_i=0$ の項がある場合は $s$ の制限を Fourier 展開し、各文字をこの $c_i=0$ の関数に吸収する。$a_i$ は可逆である。区間内の一つの等差数列の指示関数の正規化 Fourier 係数の絶対和は等比級数から $O(\log N)$。線形位相は $j\ge2$ のノルムを変えない。

ここで有限体上の初等的な一般化 von Neumann 不等式を使う。注目する形式を $l$、ほかの形式を $l_1,\ldots,l_s$ とすると、平均の絶対値は、ほかの各関数の一様上界の積と注目する関数の $U^{\max(2,s)}$ の積以下。実際、$l_i(v_i)=0,\ l(v_i)=1$ となるベクトルを選び、各方向に沿った平均を挿入して順に Cauchy–Schwarz で $l_i$ 上の関数を落とす。残る $l$ の立方体の各増分は独立一様。$s=1$ では平均の絶対値を $U^2$ で抑える。

正規化をブロックに戻す費用は $(N/R)^2\ll L^{2B}$。ほかの費用も $O_D(L^{r+1})$ で済む。$j\le r+1$ なので (345) の $D$ を十分大きくすれば全ブロックを足しても (346) が従う。$\square$


## 41.3　局所因子への交換

$i<j$ ごとに
$$
      (a_i c_j-a_j c_i)q+a_i d_j-a_j d_i=0
$$
を満たす高々一つの $q$ を外す。左辺の積と $\prod_i a_i$ を掛けた非零整数を $\Delta$ とすれば $\log|\Delta|=O_{B,r}(L)$。$p\nmid\Delta$ で $\nu_p=r$。$D>B$ として、$p>w$ の因子の積は $1+O_r(L/w)$ である。$p\le w$ の因子の積は $O_D((\log w)^r)$ 以下。これは零因子があっても有効。

$g=1$ として $C_w$ の積の和を考える。$p\mid m$ の条件を先に抜き、他の $p\le w$ での禁止条件に包除を使う。$K=\lceil C\ell\rceil$ 近くの連続した奇偶二段の Bonferroni 不等式を使えば、主項に関するはさみ幅は正規化因子を除いて
$$
         \frac1{K!}\left(\sum_{p\le w}\nu_p/p\right)^K
        \le \frac{(r\sum_{p\le w}1/p)^K}{K!}.
$$
ここでは各多項式が $p$ で恒等的に 0 になる場合は、初めから $C_w$ の積が 0 で計算を終える。それ以外の $\nu_p$ は高々 $r$。上式は任意の固定対数べきより小さくなる。法の積による端数の誤差は、中国剰余定理で各剰余の個数を数えると合計 $(2rw)^{K+2}=Q^{o(1)}$ 以下。$|I|$ で割り $O_D((\log w)^r)$ を掛けても十分小さい。よって (346) と Markov 不等式、対数べき個の和集合評価で (343) を得る。$\square$

**重みの取り外し。** (343) は $x$ の上で上限と全変動の和が $L^{O(1)}$ の関数を掛ける形にも、誤差の指数を調整して部分和で使える。関数は $q$ に依存してよい。特に $1/\log(\max(2,F_i))$ を掛けて素数指示関数に戻せる。主項では同じ関数を $I'$ 全体にわたり足す。$F_i=x+t_iq,\ t_i\ge1$ ならこの因子は一様に $L^{-1}(1+O_B(\ell/L))$ である。$t_i=0$ のときは小さい $x$ の影響を考慮し、因子をそのまま残せばよい。

**位置付け。** Sun-Kai Leung, [Pseudorandomness of primes at large scales](https://arxiv.org/abs/2407.05380v2), Conjecture 1.1 と Theorem 2.2 を参照。そこで使われる HL[$q$] は全ての大きな $q$ が対象である。(343) はその予想全体を解決しない。$I$ の長さを $\varphi(q)\log q$ 程度に延ばすには、$x=b+jq$ と分割して $0\le j\ll L$ の同じ式を足せる。$t_i=0$ のときの $(x,q)>1$ という例外は第42章のように処理できる。線形形式へ順序を交換する手法は Kravitz–Woo–Xu, [The distribution of prime values of random polynomials](https://arxiv.org/abs/2512.03292v1) などと共通である。ここでは両係数を平均した一つの答えから、公差を指定した後の分布を取り出すため、(346) で片方の変数に任意の有界関数を許した。


**追加の先行結果の照合。** E. Zambrano の [解説第3章](https://github.com/eduardo-zambrano/first-primes-in-an-arithmetic-progression/blob/main/03-main-theorem.qmd) が記す *Simultaneous prime-tuple asymptotics and quenched Poisson laws for almost all moduli* の Theorem 1.1 は $J=(Q,2Q],I'\subset(0,q],|I'|\ge qL^{-C},1\le t_i\le L^B,m=1$ に当たる結論を既に提示している。この範囲の結果は本研究での独立の再導出とする。照合したのは著者の解説で、査読状況や原稿の全証明は未確認。同解説では二次平均と約数展開を使う。ここでは (346) の直接の双対化によって、所定の二つの短区間、傾きと切片、追加の合同条件に対応した。固定形の先行結果には Matthiesen–Teräväinen–Wang [Theorem 1.3](https://arxiv.org/abs/2405.12190v3) もある。
