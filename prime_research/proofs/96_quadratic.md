# 96　二次の質問を加えたときの誤差

本章の評価では、異なる周波数に対して別々の桁集合を選ぶと第66章を使えなくなる。桁集合を選ぶ順序と重みを明記する。

## 96.1　観測の書き方

第94章の $V,J,d,n$ について $2d-n\ge\delta N$。$\mathcal E$ を、指定された有限個の二次以下の位相 $P_i$ が指定値と等しいという条件全ての共通部分とする。指定値を引いて $P_i=0$ と書く。各 $P_i$ は分母 $2^{s_i}$ の値を取るとし、$\sum_i s_i\le m$。例えば通常の二次式の偶奇には $s_i=1$、整数としての桁和を 4 で割った余りには $s_i=2$ でよい。$\mu=\Pr_V(\mathcal E)$。
$$
 G=\prod_i\mathbb Z/2^{s_i}\mathbb Z,\qquad
 P_\lambda=\sum_i\lambda_i P_i,\qquad
 1_{\mathcal E}=|G|^{-1}\sum_{\lambda\in G}e(P_\lambda).
 \tag{712}
$$
同じ位相が複数回現れてもよい。$Q$ は別の任意の二次以下の位相とする。

**定理96.** 任意の $D>0$ と $\delta>0$ に対して $c,c'>0$ を取れる。$m\le M,\ M\ge1,\ M\le c\sqrt N$ なら、$\mathcal E$ と $V$ だけから決まる非負の重み $w_C$ が存在し
$$
 \begin{split}
 &C\subset J,\quad |C|\ge\delta N/2,\quad \sum_C w_C\le\mu+e^{-DM},\\
 &\left|\mathbb E_V 1_{\mathcal E}e\left(Q(x)+\sum_{j\in J}\beta_jx_j\right)\right|
 \le\sum_C w_C \exp\left(-c'\sum_{j\in C}\|4\beta_j\|^2\right)
 \end{split}
 \tag{713}
$$
が全ての $\beta$ と全ての $Q$ に同時に成立する。重みはもちろん $\delta,D,M$ に依存してよい。

### 第一段階　同時に残るモード

補題95aで分割し、各部分で示せばよい。得た部分を改めて $V$ と書き、$2d-n\ge3\delta N/4$、(708) を使う。$R=KM$、$K$ は $\delta,D$ だけで大きく決める。$H_\lambda=T_{P_\lambda}$ とする。
$$
 W=\langle\lambda:\operatorname{rank}H_\lambda\le2R\rangle\ \subset G.
$$
(710) の補正を $H_\beta=\sum b_j\ell_j^{\otimes2}$ と書く。$\operatorname{rank}(T_Q+H_\beta+H_\lambda)\le R$ となる $\lambda$ は、全て一つの $W$ の剰余類に入る。二つあれば行列の差の階数が高々 $2R$ であるためである。該当する $\lambda$ がなくても任意の一つの剰余類を選んでよい。

選んだ剰余類以外の寄与は (706),(711) の幾何平均を使い、共通の $C_0$ を選んで
$$
 \le e^{-c_\delta R}\exp\left(-c_0\sum_{j\in C_0}\|4\beta_j\|^2\right),
 \qquad |C_0|\ge3\delta N/4 .
 \tag{714}
$$
(712) の係数の絶対値の総和が 1 なので、ここに $|G|$ を掛ける必要はない。

### 第二段階　低階数の条件を先に固定

$\mathcal E_0=\{P_\lambda=0\ (\lambda\in W)\}$。選んだ剰余類を $\lambda_*+W$ とすると、その指示式への寄与はちょうど
$$
 (|W|/|G|)\,1_{\mathcal E_0}\, e(P_{\lambda_*}).
 \tag{715}
$$
$Q=0,\ \beta=0$ の計算で零剰余類を採用すれば
$$
 \left| (|W|/|G|)\Pr_V(\mathcal E_0)-\mu\right|\le e^{-c_\delta R}.
 \tag{716}
$$

$W$ は定義の生成元のうち高々 $m$ 個で生成できる。真に拡大するたびに位数は少なくとも倍になる。各生成元 $\lambda_i$ の $H_{\lambda_i}$ の核の共通部分は余次元 $\le2Rm$。その各平行移動上で全ての $P_{\lambda_i}$ は一次以下となる。一次位相は定数と $\mathbb F_2$ 線形写像の半分の和なので、高々 $m$ 個の追加の線形条件で全ての値を固定できる。従って $\mathcal E_0$ は、$V$ での余次元が高々 $2Rm+m$ の互いに交わらないアフィン空間の和に書ける。これらは $\beta,Q,\lambda_*$ に依存しない。

$c$ を十分小さくすると $2(2Rm+m)\le\delta N/4$。各空間上で $Q+P_{\lambda_*}$ に補題94を使えば $|C|\ge\delta N/2$ を確保できる。(715) での空間の重みはその確率に $|W|/|G|$ を掛けたものなので、全重みは (714),(716) から $\mu+2e^{-c_\delta R}$ 以下。$K$ の選び方で (713) となる。最初の分割に応じてそれぞれの重みを平均する。$\square$

## 96.2　なぜ一つの剰余類なのか

例えば $J$ が離れていると、ある $\theta$ では多数の $2^j\theta$ が $1/4$ や $3/4$ に近くなる。通常の二次式だけでも、桁和の第 2 ビットは $\sum_{i<j}x_ix_j\bmod2$ である。桁和の偶奇も知れば 4 での余りが分かる。このような共鳴があるため、(712) 中の高階数のモードを全周波数で最初に捨てる方法には穴がある。(715) は共鳴する一群を丸ごと残し、その代表元を自由な二次位相として扱う。このおかげで重みが周波数によって変わらない。
