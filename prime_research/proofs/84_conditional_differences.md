# 84　差が割り切れる数を数える

## 84.1　同じ記録と同じ余り

$F=F_1$ または $F_2$、$I\subset F$ とする。段 $a$ を固定し、ブロックごとに独立に第83章の記録と値を作り、$Y=\sum_{i\in I}Y_i^a,\ \Lambda=(\Lambda_i^a)_{i\in I}$ とする。法 $r$ は正の奇数、$V=(\Lambda,Y\bmod r)$。$V$ の下で独立に同分布で取り直した $Y'$ に対し $D=Y-Y'$ と置く。
$$
 K'_r(\theta)=\mathbb E e(\theta D)
   =\mathbb E|\mathbb E[e(\theta Y)\mid V]|^2
   \ \ge\ \prod_{i\in I}(1-d_{a,i}(\theta+w/r)^2)
 \quad(w\in\mathbb Z).
 \tag{646}
$$
$e(wY/r)$ を掛けても左の二乗は変わらず、$V$ から $\Lambda$ だけに条件を減らすと二乗平均は減る。その後は独立性を使った。各ブロックの桁範囲が重ならないので、$Y$ は各ブロックの値全てを決める。従って
$$
 \Pr(D=0)
 \le\sum_{\lambda,v\bmod r}\max_y\Pr(\Lambda=\lambda,Y\bmod r=v,Y=y)
 \le r e^{-cB|I|}.
 \tag{647}
$$
最初の和で $\lambda$ は記録を走る。条件つき最大確率で一致確率を抑え (645) を使った。特定の余りだけを選び取っていないことに注意する。

$I$ が連続 $M$ 桁の中にあれば、下端の冪を取り去った $D$ の絶対値は $2^M$ 以下である。この操作は奇素数で割り切れるかに影響しない。奇素数の集合 $\mathcal P\subset(e^m,e^{m'}]$ について
$$
 \sum_{p\in\mathcal P}\frac1p\sum_{b\bmod p}K'_r(b/p)
 =\sum_{p\in\mathcal P}\Pr(p\mid D)
 \le\frac{M\log2}{m}+\exp(m'+\log r-cB|I|).
 \tag{648}
$$
数え上げの核は、0 でない整数に含まれる $e^m$ より大きな素因数の数である。

## 84.2　少数のブロックを無視しても使える形

$Z=B$、$C_0$ は固定した大きい定数。$1\le r\le\exp(C_0 Z\log Z)$ とする。$a=1,2$、$\tau>0$ として
$$
 \mathcal B_{a,p}(r)=
 \left\{ b\bmod p:\exists w\bmod r,\quad
  \#\{i\in F:d_{a,i}(b/p+w/r)>N^{-\sigma/10}\}\le \tau n\right\}.
 \tag{649}
$$

**補題84.** $\tau=\tau(C_0,\delta,t)>0$ を十分小さくすると、一様に
$$
 \sum_{\substack{2<p\le e^{2Z}\\p\nmid r}}
 \frac{|\mathcal B_{a,p}(r)|}{p}\ll N^2 .
 \tag{650}
$$

**証明。** $k_0=\lceil C_1\log N\rceil$ とし、$cBk_0\ge 2Z+C_0Z\log Z+1$ となるよう $C_1$ を先に大きくする。$I$ を $F$ の $k_0$ 元部分集合から一様に採る。(648) は $M=N,m=\log2,m'=2Z$ で常に $O(N)$。一方、各 $b\in\mathcal B_{a,p}(r)$ について一つの $w$ を固定し、その例外ブロックと $I$ が交わらない確率は
$$
 \ge (1-2\tau)^{k_0}\ge N^{-1}
$$
とできる。実際 $k_0=o(n)$ である。交わらなければ (646) の右辺は $(1-N^{-\sigma/5})^{k_0}\ge1/2$ である。$I$ で平均すると (650) が従う。$\square$

## 84.3　多くのブロックにまたがる周波数の費用

第0段で $K_A$ を使うと、全ての実数 $\theta$ と正の整数 $r$ について
$$
 \sum_{w\bmod r}K_A(\theta+w/r)
 \le \sum_{w\bmod r}K_A(w/r)=:\mathcal G_A(r)
 =r\Pr(r\mid D_A).
 \tag{651}
$$
$D_A$ は $\sum_{i\in A} X_i$ の独立な二標本の差。左辺は $r\mathbb E[e(\theta D_A)1_{r\mid D_A}]$ なので絶対値を取ればよい。$\mathcal G_A^\circ=\mathcal G_A-1$ とする。

$A'\subset A$ を固定個数のブロックを無作為に残した集合とし、除く割合を $\lambda$ とする。$D_A$ と区別して $E_A(\theta)=-\log K_A(\theta)$、0 の負対数は $+\infty$ とする。すると
$$
 K_A(\theta)\le \exp(-\lambda E_A(\theta))\,\mathbb E_{A'} K_{A'}(\theta).
 \tag{652}
$$
$K_A>0$ のとき $\mathbb E_{A'}E_{A'}=(1-\lambda)E_A$ に Jensen を使えばよい。$K_A=0$ では自明である。後で少しだけブロックを除く度にこの不等式を使う。
