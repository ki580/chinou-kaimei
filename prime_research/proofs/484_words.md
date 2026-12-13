# 484　並びと長さを同時に予測する二点の式

## 484.1　何を示すか

整数 $q\ge1$ を固定し、$U_q=(\mathbb Z/q\mathbb Z)^\times,\ \phi=|U_q|$ とする。法 1 は一つの記号とする。$r\ge2$、$c_1,\ldots,c_r\in U_q$、$s_1,\ldots,s_{r-1}\ge0$ も固定する。$p_n\in[X,2X)$ から一様に選び、$L=\log X,\ v=\log L$ とし
$$
 \mathcal W(\mathbf c,\mathbf s)=
 \mathbb E\left[
 \prod_{j=1}^{r}1_{p_{n+j-1}\equiv c_j\bmod q}\,
 \exp\left(-\sum_{j=1}^{r-1}s_j\frac{p_{n+j}-p_{n+j-1}}L\right)
 \right]. \tag{2138}
$$
$\mathbf s=0$ なら指定した余りの並びの確率。$q=1$ なら連続する距離の同時 Laplace 変換である。

次の二通りの実際の素数への仮定を区別する。

* 第389章の **H**。法が平方因子を持たないとき、また一般の法で始点の余りを指定せず**差だけ**を見るときに使える。
* **H$_5$**。H のずらし幅の上限 $L^3$ を $L^5$ に広げる。任意の固定法の全ての並びで使える。等差数列別の素数組の式は仮定しない。

いずれも未証明である。第485章の定常な人工世界の対応する量には、素数に関する仮定は不要である。$s_j$ は固定有界区間で一様としてよい。

## 484.2　式

$p\mid q$ だけを除いた二点の特異級数と、法 $q$ での方向 $h$ を選ぶ重みを
$$
 S^{(q)}(d)=\prod_{p\nmid q}
 \frac{1-(2-1_{p\mid d})/p}{(1-1/p)^2},\quad
 K_h(d)=q\,1_{d\equiv h\bmod q} S^{(q)}(d)
 \quad(d=1,2,\ldots). \tag{2139}
$$
とする。$S^{(1)}(d)=\Sigma(d)$、奇数では零。$K_h$ はそれぞれ平均 1 を持つ。$t_i=(1+s_i)^{-1}$、$i<j$ について $f_{ij}$ を平均 $t_i,\ldots,t_{j-1}$ の独立な指数分布の和の密度とする。値は右から連続とする。$\mathbf s=0$ なら $f_{ij}(x)=e^{-x}x^{j-i-1}/(j-i-1)!$。

**定理案484。** 上の仮定と適用範囲で、任意の $\varepsilon>0$ について
$$
 \begin{split}
 \mathcal W(\mathbf c,\mathbf s)
 &=\frac{\prod_i t_i}{\phi^r}
 \left[
 1+\frac1L\left\{-\kappa\sum_i s_i t_i-\frac12\sum_i s_i^2t_i
    +\sum_{1\le i<j\le r}\mathcal B_{ij}(L)\right\}
 +O_\varepsilon(L^{-2+\varepsilon})\right],\\
 \mathcal B_{ij}(L)
 &=\frac1{\phi^2}\sum_{a,b\in U_q}
 (\phi1_{a=c_i}-t_i)(\phi1_{b=c_j}-t_{j-1})\\
 &\hspace{23mm}\cdot\sum_{d\ge1}
       (K_{b-a}(d)-1) f_{ij}(d/L).
 \end{split}\tag{2140}
$$
ここで $\kappa=2\log 2-1$。第485章の世界で $\ell=L$ を固定する場合に限り $\kappa=0$ に置き換える。H だけで一般の $q$ の差を見る場合には、両辺を指定した差列を持つ $\mathbf c$ 全てで足した式が結論である。$O$ の定数は $q,r$、$s_i$ の上限にも依存してよい。

有限の $L$ に対して**二点だけ**の計算を残すのが重要である。内側の和を漸近展開すると、素数の余りの偏りの既存の予想が得られる。ただし展開時の誤差は (2140) より大きくなり得る。第483章の消え残りは、その段階の区別が大切な例である。一方 (2140) は各幅での確率を与える第476章よりなめらかな観測に限る。

## 484.3　特に簡単な帰結

$q$ が奇素数で $j\ge1$ に対し、$D_j=p_{n+j}-p_n$ とする。H の下で
$$
 (q-1)\Pr(q\mid D_j)-1
 =\frac1L\sum_{d\ge1}
  \big(q1_{q\mid d}S^{(q)}(d)-\Sigma(d)\big)
  \pi_{j-1}(d/L)+O_\varepsilon(L^{-2+\varepsilon}). \tag{2141}
$$
$\pi_m(x)=e^{-x}x^m/m!$。実際、長さ $r=j+1$ の全ての並びを $(\phi 1_{c_1=c_r}-1)$ 倍して加える。始点か終点のどちらかを含まない項は消える。残る二点について、$a,b$ を独立一様に取った $K_{b-a}(d)$ の平均は $\Sigma(d)$ である。これは各 $p\mid q$ で $a,a+d$ がともに単元になる割合を戻す計算であり、合成数でも同じである。

法 5 で二つ先を選ぶと (2141) の主な項は $-3/(2L)$。この式の誤差がどこまで小さくなり得るかを後でリーマン予想と直接結び付ける。
