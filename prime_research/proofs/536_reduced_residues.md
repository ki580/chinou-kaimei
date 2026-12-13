# 536　任意の法における既約剰余の奇数次

$Q$ は任意の正整数、$h\ge2$ を整数とする。一様に選んだ $n\bmod Q$ に対し
$$
 X=\#\{1\le i\le h:(n+i,Q)=1\},\quad
 \delta=\varphi(Q)/Q,\quad \lambda=h\delta,\quad
 m_j=\mathbb E(X-\lambda)^j .
$$
これは禁止する剰余を $p\mid Q$ で独立に選ぶ世界の、間引く前の個数そのものである。$\mu_{2k}=(2k)!/(2^kk!)$ とする。

## 536.1　三次までの情報で全ての固定次数を記述する

$k\ge2$ 固定、$\epsilon>0$。法に一様に
$$
 \boxed{\begin{aligned}
 m_{2k}&=\mu_{2k}m_2^k+O_{k,\epsilon}(\lambda+\lambda^{k-1+\epsilon}),\\
 m_{2k+1}&=\binom{2k+1}{3}\mu_{2k-2}m_3 m_2^{k-1}
                   +O_{k,\epsilon}(\lambda+\lambda^{k-1/2+\epsilon}).
 \end{aligned}}\tag{2294}
$$
$h$ と $Q$ に大小条件を課さない。**誤差の尺度も $\lambda$ だけでよい。** 分散や三次が小さい法では相対評価とは限らない。$Q\mid h$ なら $X$ は定数になる。

**証明。** 第515章で $p\mid Q$ だけの積を用い、第534章を適用する。打切りは $Q$ の大きさに依存しない。階乗母関数が $\mathbb E(1+u)^X=Z(\delta u)$ で、$Z$ はこの素数集合に対応するので、第510章の $K_l$ に対し通常の累積量は
$$
 \kappa_j=\sum_{l=1}^j
       \left\{\begin{matrix}j\\l\end{matrix}\right\}\delta^l K_l .
$$
波括弧は第二種 Stirling 数である。$K_1=h$。$l=2,3,4,5,6,\ldots$ の上界指数 $e_l$ はそれぞれ $1,1,1,3/2,2,\ldots$、$l\ge6$ で $l/3$ である。$0<\epsilon<1/2$ としてよく、
$$
      \delta^l h^{e_l+\epsilon}
        =\lambda^{e_l+\epsilon}\delta^{l-e_l-\epsilon}
        \le\lambda^{e_l+\epsilon}.
$$
$\lambda\le1$ の場合は全て $O(\lambda)$、$\lambda\ge1$ なら $e_l$ の単調性が使える。中心化で一次は消える。分割公式で、一組の大きさが $j$ なら $j/2-e_j$ は二点で 0、三点で $1/2$、四点以上で少なくとも 1。各次数に初めは $\epsilon/(2k+1)$ を用いれば (2294) となる。$\square$

## 536.2　位置づけ

[Bloom–Kuperberg](https://arxiv.org/abs/2312.09021v2) Theorem 1 は $m_{2k+1}\ll_k(\log h)^{O_k(1)}(\lambda+\lambda^k)$ を与えている。そこでは $M_j(Q,h)=Qm_j$ という規格化である。今回、次数が五以上のとき主項になり得る部分を、測定可能な三次と分散にまで減らした。対数因子を一切許さない一様上界 $m_{2k+1}\ll_k\lambda+\lambda^k$ は、既知の分散上界 $m_2\ll\lambda$ と合わせると、**三次で示せば全てで成り立つ**。全ての奇数次に三次も含めるなら逆も成り立つ。この章だけで任意の法の三次を決定したとは言えない。
