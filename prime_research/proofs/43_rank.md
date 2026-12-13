# 43　次の位置を当てる最良の確率

第42章の実験を続ける。公差 $q$、過去に素数だった時刻 $R$、剰余情報 $m,b$、$I'$ を知る。隠した $x$ について、それ以上の問い合わせはできない。正整数を $k$ 個まで挙げて、そのどれかが $T$ になる確率の上限を $P_k$ とする。計算能力には制限を置かない。乱択しても決定的なリストの成功率の平均にしかならない。

## 43.1　一度で当てる場合と短いリスト

$$
 v=\prod_{\substack{p\mid m\\p\nmid q}}(1-1/p),\qquad
 \sigma=\mu v,\qquad
 M(y)=\prod_{\substack{p\le y\\p\nmid qm}}(1-1/p)^{-1}.
$$
$m\le L^B$ なので $v\gg_B 1/\log\ell$。**定理案 43a。** 第42章と同じ意味で例外外の $q$ について、$k\ge1,\ f=\sigma/k\to\infty$ なら一様に
$$
             P_k=(1+o(1))\frac{k}{\sigma}
       \begin{cases}
         1 & R=\varnothing,\\
         M(\log f)& R\ne\varnothing.
       \end{cases}
 \tag{356}
$$
一回に限れば
$$
 P_1\sim\begin{cases}
  1/\sigma& R=\varnothing,\\[2mm]
  \displaystyle\frac{e^\gamma\log\ell}{L}
         \prod_{\substack{p\mid q\\p>\ell}}(1-1/p)^{-1}
        &R\ne\varnothing .
 \end{cases}
 \tag{357}
$$
$\gamma$ は Euler 定数。$p>\ell$ で $p\mid m$ の逆数和は $o(1)$、$\log\sigma=\ell+O(\log\ell)$ だから (356) に Mertens の積を使えばよい。

例えば $q$ が大きな奇素数で $m=1$ の場合、過去を一つも知らなければ $P_1\sim1/\log q$。時刻 0 が素数と分かれば、一度で当てる最良の確率はその約 $e^\gamma\log\log\log q$ 倍になる。**当てる時刻の作り方**は $p\le\ell/2$ の素数の積だけ進むこと。過去をさらに固定個数知っても (357) の主項は増えない。平均待ち尺度に比べて小さい時間のうちに、どの小素数の時計にも既知の安全な位置でもう一度会えることが理由である。

## 43.2　遠い時刻が極大にならない保証

(348) は有界な倍率の窓しか扱わない。ここでは全時刻の最大を比較するので別の上界を用意する。$\mu\le n\le L^4$ の整数に対し
$$
        \Pr(T>n)\ll \mu/n+L^{-5}.
 \tag{358}
$$
実際 $Y=\sum_{t=1}^n\mathcal P(x+(s+t)q)/L$ とすると、(353) と (352) から
$$
 \begin{aligned}
    \mathbb E Y&=n/\mu+O(L^{o(1)}/\mu),\\
    \mathbb E Y^2&=(n/\mu)^2+O(n L^{o(1)}/\mu^2+n/\mu).
 \end{aligned}
$$
二次の非対角項は最後の一点から順に (352) を使う。対角項には $\mathcal P/L\le2$ を使った。(353) の $M$ は 30 以上にできる。分散を平均の二乗で割ると (358)。対数を外してから二次の差を取ると $O(\ell/L)$ の余分な相対誤差が出るので、ここでは重みのまま使った。

$1\le t\le L^4$ で、$h=s+t$ が全ての $p\mid m,\ p\nmid q$ の禁止位置を避けるとき $t$ を許可する。$W(t)$ は $h=s+t,\ U=R$ での (351) を $p\nmid qm$ 全体に掛けたもの。すると
$$
 B_R(s+t)=\mathbf1_{\rm 許可}\,W(t)/v.
$$
$R$ が空なら $W=1$。どの場合も (354) から
$$
        \Pr(T=t)\le(1+o(1))
               \mathbf1_{\rm 許可}\, W(t)/\sigma+O(Q^{-1/2}).
 \tag{359}
$$
$t=o(\mu)$ では (348) により等号の形でよい。

## 43.3　短いリストの構成

$y=\log f$。$R\ne\varnothing$ なら $D$ を $p\le y/2,\ p\nmid qm$ の素数の積とし、空なら $D=1$ とする。$D\le f^{1/2+o(1)}$。$1\le t\le \mu f^{-1/4}$ の $D$ の倍数のうち許可されたものを選ぶ。$D$ は $m$ と素なので包除から個数は
$$
         v\mu f^{-1/4}/D + O(2^{\omega(m)}).
$$
主項は $k f^{1/4-o(1)}$ 以上であり、$k\ge1,\ f=\sigma/k$ から $L^{1/4-o(1)}$ 以上でもある。従って $k$ 個選べる。$R$ が空でなければ $s\in R$、従って $p\mid D$ ごとに既知の時刻 $s$ と衝突し、最大値が得られる。$p>y/2$ では非衝突でも因子は $1-O_{|R|}(1/p^2)$ 以上。$M(y/2)\sim M(y)$ なので $W(t)\ge(1-o(1))M(y)$。これと (359) の等号形で下界を得た。

## 43.4　どのリストもこれを超えない

$n=\lceil \mu f^2\rceil$ とする。(358) の尾は $o(1/f)$。空の $R$ なら (359) で終了する。以下 $R\ne\varnothing$ として、許可された $t\le n$ のうち任意の高々 $k$ 個に対し
$$
            \sum_{\rm 選択} W(t)\le(1+o(1))k M(y)
 \tag{360}
$$
を示す。

(351) の非衝突因子は高々 1。$\log y/\log\ell\to1$ の場合、$p\le\ell$ までは上界 $M(\ell)\sim M(y)$ を使い、$p>\ell$ で $\prod_{a\in R}(s+t-a)$ を割るものの逆数和は $O_{B,|R|}(1/\log\ell)$。よって各点で十分である。残る場合は部分列を取って $y\le\ell^{1-\eta}$、ある固定 $\eta>0$ としてよい。

$$
      G(d)=\prod_{\substack{p\mid d,\ p>y\\p\nmid qm}}(1-1/p)^{-1},
        \qquad u=y\sqrt{\log y}.
$$
すると $W(t)/M(y)\le\prod_{a\in R}G(s+t-a)$。任意の固定 $j\ge1$ と $a\in R$ に対し、許可された $1\le t\le n$ の上で
$$
         \mathbb E_{\rm 許可}\,G(s+t-a)^{ju}\le\exp(o(u)).
 \tag{361}
$$

この証明では端数を慎重に扱う。$g_p=(1-1/p)^{-ju}-1$ を積に含む素数に定義し、それ以外は 0。$G(d)^{ju}$ を平方自由な約数 $e\mid d$ に関する $g(e)=\prod_{p\mid e}g_p$ の和に展開する。$e\le n^{1/2},g(e)>0$ なら $m$ と互いに素なので、許可された $t$ における $e\mid s+t-a$ の割合は
$$
          \frac{nv/e+O(2^{\omega(m)})}{nv+O(2^{\omega(m)})}
             =(1+o(1))/e
$$
と一様に評価できる。従って短い約数の寄与は
$$
      \le(1+o(1))\exp\Big(\sum_{p>y} g_p/p\Big)=\exp(o(u)).
$$
最後は $g_p\ll_j (u/p)\exp(O_j(\sqrt{\log y}))$ を使った。

長い約数は $\delta=\eta/4$ として各 $d=s+t-a$ で
$$
 \sum_{\substack{e\mid d\\e>n^{1/2}}}g(e)
       \le n^{-\delta/2}\prod_{p\mid d}(1+g_pp^\delta)
       \le n^{-\delta/2}\exp(o(\ell))=o(1).
$$
実際 $\log d=O_B(\ell)$ なので $\sum_{p\mid d}p^{-1+\delta}\ll_{B,\delta}\ell^\delta$、また $u\le\ell^{1-\eta+o(1)}$。これで (361) が示された。

$j=|R|$ として Hölder により $W/M(y)$ の $u$ 乗平均も $\exp(o(u))$ 以下。許可された数は $(1+o(1))nv\sim k f^3$。もう一度 Hölder をリスト上に使うと、(360) の右辺で 1 に置き換える倍率は
$$
           \exp((3\log f+o(1))/u+o(1))=1+o(1)
$$
以下。これで (360)、従って (356) が証明された。$\square$


## 43.5　典型的な長さのリストでの利得

$k/\sigma$ が正の定数程度なら、最も高い山だけを狙う (356) から、全ての山を順に使う式へ移る。各 $p\nmid qm$ に独立な一様剰余 $U_p$ を取り、$Y_p$ を (351) に $U=R,h=U_p$ を入れた値、$Y_*=\prod_{p\nmid qm}Y_p$ とする。$Y_p$ は確率 $\nu_p(R)/p$ で $p/(p-1)$、残りは非衝突値である。積は $L^2$ 収束する。実際 $\mathbb E Y_p=1$、$\mathbb E(Y_p-1)^2=O_{|R|}(p^{-3})$ が大きな $p$ で成立する。特に $\mathbb E Y_*=1$、二次モーメントは一様有界。零になってもよい。

**定理案 43b。** $\tau=k/\sigma$ が正のコンパクト区間内にあるとする。$\log_+(0)=0$、正の引数では $\log_+(u)=\max(0,\log u)$ とする。$\lambda$ を
$$
          \mathbb E\log_+(Y_*/\lambda)=\tau
$$
の一意な正の解とすると
$$
                    P_k=\mathbb E(Y_*-\lambda)_++o(1).
 \tag{362}
$$
$Y_*$ の分布は $q,m,R$ ごとに作る。これらが収束する必要はない。$R$ が空なら $1-e^{-\tau}+o(1)$。$R\ne\varnothing$ では早い時刻ほど高く、かつ既知の素数との合同の重なりが大きいほど高い点数 $e^{-t/\mu} W(t)$ で許可された候補を並べればよい。

**証明。** $1\le t\le C\mu$ の許可された時刻に、重み $1/\sigma$ で点 $(t/\mu,W(t))$ を置く。固定 $C$ のもと、この測度の積分は、$[0,C]$ の Lebesgue 測度と $Y_*$ の分布の積に近づく。必要な試験関数は
$$
                (e^{-u}y-\lambda)_+,\qquad\lambda\ge0
$$
であり、誤差は $\lambda$ に一様である。これを確認する。$W$ の積を $p\le\ell/2$ で切る誤差は (352) の証明から相対 $o(1)$ で、一次モーメントも有界。切った積の周期は $P\le L^{1/2+o(1)}$ で、$m$ と素。$P$ の各剰余での許可数は、どの区間でも主項から $O(2^{\omega(m)})$ 以内。積の上限は $O(\log\ell)$。部分和により積分の端数と変動からの誤差は $O_C(P\,2^{\omega(m)}\log\ell/\sigma)=o(1)$。$P$ 上の平均は小さい $Y_p$ の独立積そのもの。残りを $L^2$ 収束で戻せばよい。

有限個の非負の点数 $a_t$ の上位 $k$ 個の和は
$\inf_{\lambda\ge0}(k\lambda+\sum_t(a_t-\lambda)_+)$ である。(348) を使って許可された時刻の点数を $e^{-t/\mu}W(t)$ とすれば、各確率は点数を $\sigma$ で割ったものと、合計の絶対誤差 $o(1)$ で合う。$C\mu$ より後を外す誤差は (350) で $e^{-C}+o(1)$。積分も同じ大きさ以下の尾を持つ。$C\to\infty$ により
$$
 P_k=\inf_{\lambda\ge0}\left\{
       \tau\lambda+\int_0^\infty
             \mathbb E(e^{-u}Y_*-\lambda)_+\,du\right\}+o(1).
$$
$\lambda>0$ で波括弧の微分は $\tau-\mathbb E\log_+(Y_*/\lambda)$。期待値は正の間で連続かつ狭義減少し、$\lambda\downarrow0$ で発散する。解を入れれば (362) が得られる。$\square$

**同じ観測情報での費用。** 近似点数は $p\le\ell/2$ と $p\mid m$ の因子で作れる。固定 $C$ の窓を全て列挙しても候補は $O(L)$ 個。素数因子の計算、$\mu$ の近似、$\alpha$ の精度は第42.5節を参照。最大のものを選ぶのに $\sigma^{-1}$ 倍する必要はない。$o(1)$ の点数誤差が各時刻であっても、許可された $O_C(\sigma)$ 個を足した確率誤差は $o(1)$。短いリストの主項を達成するには第43.3節の簡単な倍数列だけでよい。$\mu$ や $\sigma$ が判明しない場合は相対 $o(1)$ の近似を使い、端を丸めても同じ証明が通る。
