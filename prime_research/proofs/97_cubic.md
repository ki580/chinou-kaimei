# 97　三次式の観測と任意の二進桁の混合

## 97.1　三次の評価

**定理97.** 第96章の $\mathcal E$ で次数を三次以下まで許す。任意の $D,\delta>0$、$1\le M\le c\sqrt N,\ m\le M$ に対し、十分小さい $c=c(\delta,D)>0$ なら
$$
 \begin{split}
 &\sum_C w_C\le \Pr_V(\mathcal E)+e^{-DM},
 \qquad C\subset J,\quad |C|\ge\delta N/4,\\
 &\left|\mathbb E_V 1_{\mathcal E}\,e\left(\sum_{j\in J}\beta_j x_j\right)\right|
 \le\sum_C w_C\exp\left(-c'\sum_{j\in C}\|8\beta_j\|^2\right)
 \end{split}
 \tag{717}
$$
を全ての実数係数 $\beta_j$ に対して満たす共通の非負の重みがある。$c'>0$。分母の大きさは $\sum_i s_i\le m$ の制約で数える。通常の三次式の偶奇に加え、整数の桁和を 8 で割った余りや、桁の積の和を 4 で割った余りも対象になる。

### 使用する既知の定理

三重線形形式 $T$ のスライス階数を、一変数の線形形式と残り二変数の双線形形式の積の和に書く最小項数とする。各項で一変数の位置を変えてよい。[Lampert, *Slice Rank and Analytic Rank for Trilinear Forms*, Discrete Analysis 2025, Theorem 1.2](https://doi.org/10.19086/da.145198) は $\mathbb F_2$ で
$$
 \operatorname{srk}(T)\le5\rho(T)+4\log_2(\rho(T)+1)+29
$$
を与える。特に $\rho(T)\le R,\ R\ge1$ なら、余次元 $\le 40R$ の一つの線形部分空間上で $T$ はゼロになる。三つの引数を全て同じ部分空間に制限する。各項の一変数側を消せばよい。

### 証明

補題95aで分けた後を $V$ と書く。$2d-n\ge3\delta N/4$ とする。(712) を使い、$T_\lambda=T_{P_\lambda}$ とする。$b\in\mathbb F_2^J$ の全てについて
$$
 A_b=\{\lambda\in G:\rho(T_\lambda+\textstyle\sum_j b_j\ell_j^{\otimes3})\le R\},
 \quad W=\langle\,\bigcup_b(A_b-A_b)\,\rangle\subset G ,
 \qquad R=KM .
 \tag{718}
$$
$K\ge1$ は後で十分大きく決める。各 $A_b$ は空でなければ一つの $W$ の剰余類に入る。$\beta$ に応じて (710) の $b$ を使うと、この剰余類の外は (706),(711) により (714) で 4 を 8 に替えた評価を受ける。空なら全体にその評価を使って終わる。$0\in A_0$ なので (716) も成立する。

二つの種類の制限を**周波数を決める前に**行う。

1. $W$ を (718) に使った差から高々 $m$ 個で生成する。それぞれの上位形式は、補正が同じ二形式の和なので、余次元 $\le80R$ の空間上で消える。共通の空間に制限すると全ての $P_\lambda,\ \lambda\in W$ が各平行移動上で二次以下となる。
2. $\bigcup_b A_b$ のうち、$T_\lambda$ が張る $\mathbb F_2$ 線形空間の基底に対応する高々 $m$ 個の $\lambda_i$ を選ぶ。$T_\lambda$ が $G/2G$ を通じて加法的に決まるためである。各 $\lambda_i$ に一つの $b^{(i)}$ を選んで $\lambda_i\in A_{b^{(i)}}$ とする。余次元 $\le40R$ の空間上で $T_{\lambda_i}+\sum b^{(i)}_j\ell_j^{\otimes3}$ が消える。従ってこれらの空間の共通部分の各平行移動上で、**全ての** $\lambda\in\bigcup_b A_b$ について
$$
 P_\lambda(x)=Q_\lambda(x)+\sum_j a_{\lambda,j}\,x_j/8,\qquad
 \deg Q_\lambda\le2,\quad a_{\lambda,j}\in\{0,1\}
 \tag{719}
$$
と書ける。基底の表示で $b^{(i)}$ を足し、上位形式を打ち消せばよい。$x_j/8$ は第95章で計算した三次位相である。

これらの余次元の合計は $120Rm$ 以下。よって $c$ を十分小さくすると各部分で $2d'-n\ge\delta N/2$ が残る。$A_b$ が空でないとき代表元 $\lambda_*\in A_b$ の剰余類の寄与は (715)。各部分上で $\mathcal E_0$ は高々 $m$ 個の二次以下の位相の条件となった。これらは元の分母が異なるため単純には $\sum s_i\le m$ と言えないが、各位相は定数を除いて分母 4 にできる。実際、二次位相では $\Delta_u^2 P(x)=-2\Delta_u P(x)$ が半整数である。従って定数の値で矛盾する部分を除いて $\sum s_i'\le2m$ とできる。

定理96をパラメータ $2M$ で使う。$Q_{\lambda_*}$ は自由な二次位相として、$\beta_j$ は $\beta_j+a_{\lambda_*,j}/8$ に替えて使う。定理96の重みはこの両方に依存しない。
$$
 \|4(\beta_j+a_{\lambda_*,j}/8)\|^2\ge \tfrac14\|8\beta_j\|^2
$$
なので (717) の形になる。各部分の確率と $|W|/|G|$ を掛けた重みを集めると、(716) から総和は $\Pr_V(\mathcal E)+2e^{-c_\delta R}+e^{-2D'M}$ 以下。$K,D'$ を先に十分大きく、次いで $c$ を十分小さくすればよい。最初に分けた部分の平均を戻して完了する。$\square$

## 97.2　次数をもう一つ上げるとき

(711) は四次以上でも成立する。スライス階数を使って余次元を抑える部分には限界がある。例えば独立な多数の二次項の和を二つ作り、その積を取ると、上位形式を二変数ずつの積の和で短く表せても、少数の線形条件で消えるとは限らない。低い次数の観測による分割を直接使えるか、または上位形式の制約を変える必要がある。この章からそのまま四次の結論を出すことはできない。
