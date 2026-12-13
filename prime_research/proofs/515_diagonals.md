# 515　同じ位置を除く操作と分母の打ち切り

## 515.1　相異なる点で先に切る

固定 $r\ge2$、$H=h\ge2$、$B=4r+10$ とする。形式的な対数の公式によって
$$
 K_r(h)=\sum_{\pi\in\Pi_r}\mu(\pi,\hat1)
  \sum_{\mathbf i\in[h]^r}
  \prod_{D\in\pi}
    \left(1_{\,i_j,\ j\in D\ \text{相異なる}}\,
                \mathfrak S(\{i_j:j\in D\})\right).
 \tag{2240}
$$
同じ組の中だけで異なればよい。各組で禁止する余りを別々に選んで平均することに相当する。

固定された $\pi,\mathbf i$ で同じ組の中が全て相異なるとする。素数 $p$ の局所積を $1+u_p$ とし、
$$
 D_*=\prod_{D\in\pi}\prod_{a<b,\ a,b\in D}|i_a-i_b|,\qquad
 |u_p|\ll_r\begin{cases}1/p&p\mid D_*,\\1/p^2&p\nmid D_*.\end{cases}
$$
$1\le D_*\le h^{\binom r2}$。局所積の展開で非定数項を選んだ素数の積を $Q$ とする。$Q>h^B$ の項の絶対和は
$$
 \le h^{-B/2}\prod_p(1+\sqrt p\,|u_p|)\ll_{r,\epsilon}h^{-B/2+\epsilon}.
$$
第501章と同じく $D_*$ の素因数での積は $O_{r,\epsilon}(h^\epsilon)$ である。従って全ての位置を足しても $O_r(1)$ の誤差になる。この時点では各 $u_p$ に含まれる周波数の相殺を維持する。以後、有限個の $Q\le h^B$ のみを考える。

## 515.2　どの周波数が残るか

第500章と同じ $f_p(0)=1,\ f_p(a)=-1/(p-1)$、$a\ne0$ を使う。一点の局所因子は
$$
              \frac{1_{i\not\equiv b\bmod p}}{1-1/p}
             =\sum_{a\bmod p} f_p(a)e(a(i-b)/p).
$$
各 $D\in\pi$ で $b$ を一様独立に取ると、$u_p$ は全て零のベクトルを除き、各 $D$ で $\sum_{j\in D}a_j=0\bmod p$ のものを足した式になる。従って $Q$ を固定すると、$\alpha_j=\sum_{p\mid Q}a_{jp}/p\bmod 1$ の既約分母の最小公倍数はちょうど $Q$。$\pi$ への依存は、各組で $\sum_{j\in D}\alpha_j=0$ を課すことだけである。ただし位置の相異条件がまだ残っている。

この条件の指示関数を
$$
 \sum_{\rho\le\pi}\mu(\hat0,\rho)
             \prod_{C\in\rho}1_{i_j,\ j\in C\ \text{全て等しい}}
$$
と展開する。ここで初めて同じ位置を許した和にする。各 $C\in\rho$ に $\beta_C=\sum_{j\in C}\alpha_j$ が対応し、$\rho$ と $\boldsymbol\alpha$ を固定して $\pi\ge\rho$ で足すと (2238) の $c((\beta_C)_{C\in\rho})$ になる。位置の和は
$$
                \prod_{C\in\rho}\sum_{i=1}^h e(i\beta_C).
$$

## 515.3　まとめた周波数の係数

$s=|\rho|$、$D$ を $\beta_C$ の分母の最小公倍数とする。$D\mid Q$ である。固定された $\boldsymbol\beta,Q$ に対して、対応する局所周波数ベクトルの係数の和を取る。$p\mid D$ では、$\beta_C$ の $p$ 成分を $b_C/p$ とすると
$$
 \prod_{C\in\rho} (f_p^{*|C|})(b_C)=
           (1-1/p)^{-(r-s)}\prod_{C\in\rho}f_p(b_C).
$$
畳込みは和で正規化なし。局所の指示関数の冪を取れば直ちに分かる。$p\mid Q/D$ では全ての $b_C=0$ なので、全て零の元ベクトルを除き
$$
                         (1-1/p)^{-(r-s)}-1 .
$$
この計算が可能なのは、$\pi$ で足した後の係数が $\boldsymbol\beta$ だけで決まり、$Q$ の制限は各素数で非零成分がどこかにあるという条件にだけ関わるからである。

$D\mid Q\le h^B$ の全てで足しても、係数の絶対値の上界は
$$
 \ll_r (\log(2h))^{O_r(1)}
                 \prod_{C\in\rho} \frac1{\operatorname{den}(\beta_C)}.
 \tag{2241}
$$
実際、新たに加わる素数での係数は $O_r(1/p)$ で、$p\mid D$ の $p/(p-1)$ も Mertens の積でよい。$s=1$ なら $\beta=0$ なので、位置の和を含め $O_r(h\log^{O_r(1)}(2h))$。$s\ge2$ なら $c\ne0$ のとき全成分は非零で、幾何和の絶対値はそれぞれ $W(\beta_C)$ 以下である。

これで (2239) を適用できる。$r\ge4$ が偶数なら $s=r$ で指数の節約があり、$s<r$ は $\lfloor s/2\rfloor\le r/2-1$。$r\ge5$ が奇数なら $s=r,r-1$ にともに節約があり、それより小さい $s$ では少なくとも一冪小さい。$s=1$ も十分小さい。よって (2224) が従う。$\square$

この順序では禁止位置の周期を有限にする必要がない。仮に最初から重複位置を含めると $D_*=0$ が生じ、最初の打ち切りが正当化されない。
