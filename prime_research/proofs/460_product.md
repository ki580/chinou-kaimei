# 460　最大の素因数が一つだけ離れていても積を揃える

第459章の $T,y,Y,R_*$ を使う。残る $e$ を
$$
 e=P_0 r,\qquad P_0=1\ \text{または}\ P_0>Y\text{ の素数},\qquad
 p\mid r\ \Longrightarrow\ p\le Y
 \tag{2076}
$$
と一意に書く。$P_0$ は区画の大きさではなく実際の因子である。

$r>R_*$ はどの固定負冪よりも小さな費用で捨てられる。実際
$$
 \sum_{p\mid r\Rightarrow p\le Y}\lambda(r)r^{1/y}
 =\prod_{p\le Y}(1+\lambda(p)p^{1/y})\ll y^{O(1)}
$$
であり、$\exp(-(\log T)^2)$ を掛けられる。$P_0$ の総質量は $1+\sum_{Y<p\le 2\exp(1.5T)}\lambda(p)\ll\log(2T)$。$d$ の質量は $O(T)$。

## 460.1　固定してから積を作る

$P_0$ を固定し、**$n=dr$** を $N<n\le2N$ に分ける。$P_0$ は積に含めない。$N\ge e^T/2$、$\log N=O(T)$ で区画数は $O(T)$。固定 $r$ に許された $D$ は連続した 2 の冪であり、$d$ の制約を $n$ に移すと区間 $I_r\subset(N,2N]$ となる。$E$ は $P_0r$ で決まり、$E<D^{3/4}$ は $D$ の下端だけを動かすからである。$(n,P_0)=1$ は別に課す。以下 $\lambda(P_0)$ を外に出しておく。

$\lambda(n)$ の台では $n$ は平方因子を持たず $\lambda(d)\lambda(r)=\lambda(n)$。$r$ と $P_0$ は互いに素なので (2068) と中国剰余定理により
$$
 \frac{M\overline{P_0 r}}d\equiv
 \frac{M}{P_0 n}
 -\frac{M\bar n}{P_0}
 -\frac{M\overline{P_0(n/r)}}r \pmod 1.
 \tag{2077}
$$
逆元の法はその項の分母である。右辺で最初の二項は **$n$ を固定すると $r$ に無関係**。これが大きい $P_0$ を外に出せる理由。

## 460.2　二つの測度

$\omega_Y(n)=\#\{p\mid n:p\le Y\}$ と書き、$z=\sqrt2,\ w=1/z$。
$$
 \rho(n)=\lambda(n)w^{\omega_Y(n)},\quad
 F_\nu(n)=\sum_{\substack{r\mid n,\ r\le R_*\\p\mid r\Rightarrow p\le Y,\ n\in I_r}}
      \mathrm e_r(-\nu M\overline{P_0(n/r)}).
$$
$S_\nu$ をこの $N,P_0$ の中の指数和とする。最初の二項は係数の絶対値を 1 として外し、$(n,P_0)=1$ の制限を二乗和で落とせる。$P_0$ は全ての $r$ で単元なので制限を外しても $F_\nu$ は定義される。よって
$$
 |S_\nu|^2
 \le
 \left(\sum_{n\sim N}\lambda(n)z^{\omega_Y(n)}\right)
 \left(\sum_{n\sim N}\rho(n)|F_\nu(n)|^2\right).
 \tag{2078}
$$
第一因子は $\ll y^{z-1}$。実際、$z=1+(z-1)$ を各小素因数で展開し、そのうち後者を選んだ積で $n$ を割った商に (2064) を使う。すると
$\ll\prod_{p\le Y}(1+(z-1)\lambda(p))\ll y^{z-1}$。
第二因子について次章で
$$
 \sum_{n\sim N}\rho(n)|F_\nu(n)|^2
 \ll l^{O(1)} y^{2w-1}(\log(2\nu))^2
 \tag{2079}
$$
を示す。二因子の指数が一致する。

## 460.3　(2079) を仮定した結論

(2078) より $|S_\nu|\ll l^{O(1)}y^{\sqrt2-1}\log(2\nu)$。元の質量は $r$ ごとに (2064) で $d$ を足せば $O(y)$。高さ $\lceil L^{10}\rceil$ の (2070) で鋸歯関数に戻り、$O(T)$ 個の $N$、$P_0$ の総質量 $O(\log(2T))$ を含めても
$$
 \ll l^{O(1)}T y^{\sqrt2-1}\ll l^{O(1)}T^{(1+\sqrt2)/2}.
 \tag{2080}
$$
$T\le L^{2/3}\sqrt l$ で和を取るとちょうど (2066) の指数になる。

この部分で $z=w=1$ のままだと第一因子は有界でも第二因子の $y$ の冪は 1。最終指数は $5/6$ になる。一般の $z\ge1,\ w=1/z$ では $y$ の指数 $(z+2/z-2)/2$ が $z=\sqrt2$ で最小となる。小素因数が多い $n$ は条件を満たす分解を多く持つため、二乗和の方でそのような $n$ を軽くした。
