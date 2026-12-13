# 317　適応的な照会の分母を分解する

初期に $n\le L^{2-\delta}$ 回、上限 $M/H$、$M\ll v$ の手順を実行する。$u$ は初期後に与える。補助行 $A$ は第316章と同じである。比較法則 $Q$ は各段階の希望分布 $\pi_i(j)$ に従って位置を発生させ、潜在変数 $\xi$ に対する (1608) で答える。乱数は選んだ位置を条件に同じ法で付け足せるので以下の尤度から消える。

新しい法則 $J$ を書く。$u$ は同じ単元一様。時刻 $i$ の直前までの陽性行を $C_{<i}$ とし、$a_p$ を $U_p(C_{<i})$ で独立一様とする分布を $\nu_i$ とする。$u$ は固定して
$$
       b_i(\xi)=\sum_j\pi_i(j)\lambda_\xi(j),\qquad
       \bar b_i=\mathbb E_{\nu_i} b_i(\xi).
$$
$J$ では陽性で位置 $j$ となる確率が $\pi_i(j)\mathbb E_{\nu_i}\lambda_\xi(j)$、陰性で位置 $j$ となる確率が $\pi_i(j)(1-\bar b_i)$。後で $\xi$ を、終わりの $\nu_{n+1}$ から作る。$A$ はまた $\xi$ から作る。すると陽性全体を $C$、その個数を $b$ としたとき、照会先の確率積、$u$ と補助行の一様確率を除いた記録の密度は
$$
       (LV)^{-b}
       1_{\{\forall j\in C:(j-u,W)=1\}}
       \frac1{B(CA)}
             \prod_{i:\ {\rm 陰性}}(1-\bar b_i).
 \tag{1612}
$$
これは $\nu_i$ が陽性のたびに順に更新されるためである。この法則は $\xi$ を用いて手順を先に走らせる必要がない。

**補題317。** 任意の固定 $s>1$ に対し、$\xi$ まで含む記録で
$$
                   \mathbb E_J(dQ/dJ)^s=1+o(1).
 \tag{1613}
$$
特にこの二法則の全変動距離は $o(1)$ である。$\nu_i$ の段階では非常に小さい $U_p$ が生じてもよい。

## 317.1　位置に付ける重みと法ごとの分散

$0\le f(j)=H\pi(j)\le M$ とし、$u$ を固定する。
$$
 g(\xi)=\frac1H\sum_{j\le H} f(j)1_{(j-u,W)=1}
                         \prod_{w<p\le z}1_{j\not\equiv a_p\bmod p}.
$$
$a_p$ が集合 $U_p$ で独立一様のとき、$|U_p|\ge p/2$ の間は
$$
       \log\mathbb E\exp\left(t(g-\mathbb E g)\right)
               \ll_B t^2 M^2/w^2\qquad (|t|\le c w/M).
 \tag{1614}
$$
この大きさの条件は $n$ によらず使えるわけではない。陽性が $w/2$ 個に達したときの処理を次節で行う。

一座標を取り換えた変動の上限は $O(M/p)$。ほかを固定した条件付き分散を $\operatorname{Var}_p$ と書く。各 $\xi$ で
$$
                  \sum_p \operatorname{Var}_p(g)\ll_B M^2/w^2 .
 \tag{1615}
$$
これを確かめる。$G(j)$ を $g$ の被加算関数、$G_{-p}(j)$ を $p$ の条件だけ取り去ったものとする。剰余平均
$D_{p,h}(c)=(p/H)\sum_{j\equiv c\bmod p} h(j)-H^{-1}\sum_j h(j)$
のノルムを法 $p$ の一様二乗平均で測る。すると
$$
 \operatorname{Var}_p(g)\le \frac2{p^2}\|D_{p,G_{-p}}\|_2^2,\qquad
 \|D_{p,G_{-p}}-D_{p,G}\|_2^2\ll M^2/p.
$$
後者の差は一つの剰余だけから来る。共通の $G$ に関しては Parseval と通常の加法的大篩により
$\sum_p\|D_{p,G}\|_2^2\le (1+z^2/H) H^{-1}\sum|G|^2\ll M^2$。
$\sum_{w<p\le z}1/p=O_B(1)$ を使うと (1615) となる。

独立積のエントロピーの劣加法性により
$\operatorname{Ent}(e^{tg})\le\mathbb E\sum_p\operatorname{Ent}_p(e^{tg})$
である。これは条件付き相対エントロピーの連鎖則と、条件を増やすと相互情報量が非負になることからも直ちに出る。ここで $\operatorname{Ent}(Z)=\mathbb E Z\log Z-\mathbb E Z\log\mathbb E Z$。各 $p$ では $t g$ の振幅が 1 以下となる範囲で、平均値定理から
$\operatorname{Ent}_p(e^{tg})\ll t^2\operatorname{Var}_p(g)\mathbb E_p e^{tg}$。
従って $\psi(t)=\log\mathbb E e^{tg}$ は $t\psi'(t)-\psi(t)\ll_B t^2 M^2/w^2$ を満たす。$(\psi(t)/t)'$ を積分し、負の $t$ には $-g$ を使えば (1614) が出る。

## 317.2　尤度比のモーメントを時刻に沿って抑える

長さ $i$ の記録とその時点で $J$ から発生させた $\xi$ で測る。尤度比は
$$
       R_i=\prod_{j\le i:\ {\rm 陰性}}
          \frac{1-\lambda_\xi(\text{位置}_j)}{1-\bar b_j}.
$$
$J$ と $\xi$ の同時法について、次の一段で陽性の密度には $\pi_{i+1}(j)\lambda_\xi(j)$、陰性の密度には $\pi_{i+1}(j)(1-\bar b_{i+1})$ を掛ければよい。これは同じ $\xi$ を使う場合の**密度の関係**であり、各 $\xi$ ごとに和が 1 とは限らない。一段加えた $R_{i+1}^r$ の積分に掛かる因子は、$b=b_{i+1}(\xi),\ \bar b=\bar b_{i+1}$ と略すと
$$
 b+(1-\bar b)^{1-r}\sum_j\pi_{i+1}(j)(1-\lambda_\xi(j))^r
 \le \exp\{(1-r)(b-\bar b)+O_s(\theta^2)\}
 \tag{1616}
$$
である。ここでは $1\le r\le es$ で十分。

陽性が $\lfloor w/2\rfloor$ 個に達した時点で打ち切る。停止後の因子を 1 とし、動いている履歴では (1614) を使う。$D_i(r)=\mathbb E_J R_i^r$、$n\ge1$ として、(1616) に指数 $1+1/n,\ n+1$ の Hölder を用いると
$$
 D_{i+1}(r)\le D_i(r(1+1/n))^{n/(n+1)}
         \exp\{O_{s,B}(\theta^2+n\theta^2 M^2/w^2)\}.
$$
$b=\theta g$ であり $(n+1)\theta M=o(w)$ であることを使った。後ろ向きに繰り返すと $D_n(s)\le \exp(O_{s,B}(n\theta^2+n^2\theta^2 M^2/w^2))=1+o(1)$。下界は 1。停止が起きる $J$ 確率は各段階の陽性確率が $\le\theta$ なので $(e n\theta/\lfloor w/2\rfloor)^{\lfloor w/2\rfloor}$ 以下。停止せずに計算した $R_n^s$ も高々 $\exp(O_s(n\theta))$ なので停止を取り去れる。$A$ の条件付き法は同じだから (1613) を得る。$\square$

## 317.3　実際の初期記録への帰結

$n$ 回の希望照会を第304.3節の棄却法で $n'\le L^{2-\delta'}$ 回の一様記録から作る。$\delta'>0$ は固定。足りなければ捨て、さらに第316章の陽性数打切りを行う。補助行列 $A$ も保持した実際の測度を $P'$ とする。$\xi$ の伏せた部分は出力しない。打切り前の理想法を $Q$ とすると、対応する打切り後の理想法は $Q$ 以下である。補題316と条件付き期待値から $\int(dP'/dQ)^3 dQ\ll1$。従って
$$
 \int (dP'/dJ)^2 dJ
 \le \left(\int (dP'/dQ)^3 dQ\right)^{2/3}
         \left(\int(dQ/dJ)^4dJ\right)^{1/3}\ll1 .
 \tag{1617}
$$
初期で何を選んだかを限定せずに、分母として (1612) の積が使える。


## 317.4　同じ補助行から同じ距離を読む確率

$h(x)$ を真の次の距離とし、$P'_h$ を $h(x)=h$ の場合に限った部分測度とする。さらに
$$
                \sum_h\int(dP'_h/dJ)^2dJ=o(1).
 \tag{1618}
$$
まず第316章の一様な全記録の段階で
$\sum_h\int(dP_h/dQ)^2dQ\ll v/L$。
証明は (1610)〜(1611) で三つを二つに減らす。陰性は $1-2/L+1/L+O(v^2/L^2)$、陽性と補助行では $R_{2,a+b}$ が出る。対角と例外は以前と同じ指数的な誤差である。$x$ を出発素数の一つに固定したとき、もう一方の $y$ は $y,y+h(x)$ がともに素数であることを使う。$h(x)\le2X$ は Bertrand の定理でよい。(1607) の二つ目により係数込みで
$$
  \frac{\varphi(W)}{P_X^2}\,P_X\,\frac XW(v/L)^2\ll v/L.
$$
これは Jensen により $P'_h,Q$ に移る。$Z=\sum_h(dP'_h/dQ)^2$ とすると $\mathbb E_Q Z\ll v/L$、$\mathbb E_Q Z^{3/2}\ll1$。従って
$$
 \mathbb E_Q [Z(dQ/dJ)]\le
   (\mathbb E_Q Z)^{1/2}(\mathbb E_Q Z^{3/2})^{1/3}
             (\mathbb E_Q(dQ/dJ)^6)^{1/6}=o(1).
$$
最後は (1613)。この式が (1618) である。例えば任意の固定 $0<\epsilon<1$ に対して同じ右辺を $O_\epsilon((v/L)^{1-\epsilon})$ にできる。Hölder の指数の逆数を $1-\epsilon,2\epsilon/3,\epsilon/3$ にすればよい。
