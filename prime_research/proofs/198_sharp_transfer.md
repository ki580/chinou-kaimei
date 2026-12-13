# 198　法の大きさを監査しつつ、整数上でも積を読み出す

## 198.1　補題

$L=\log X,\ v=\log L$。起点は全整数 ($b=0$) または素数 ($b=1$)。$\rho_*=(1-b/2)/2$ とする。
$$
 x=L/v^{20},\quad Y=L^{100},\quad
 W_0=\prod_{\substack{p\le x\\p\ne Z}}p,\qquad K_0=K(W_0)=W_0/\varphi(W_0).
$$
$b=0$ なら $Z=1$、$b=1$ なら後述の一つの $Z$ を選ぶ。$Z=1$ または $Z>v$。$E\subset[-Lv^3,Lv^3]\cap\mathbb Z$ は任意で、$b=1$ では $0\notin E$ とする。$\mathcal G$ は $W_0$ の空でない剰余集合で、$b=1$ では単元に限る。$\nu$ はその割合で、$b=1$ の分母は単元数とする。全ての $a\in\mathcal G$ で
$$
 E_0(a)=\{s\in E:(a+s,W_0)=1\},\qquad
 \frac{K_0 |E_0(a)|}L\le u,\qquad
 1\le u\le\rho_*(v-100\log v)
 \tag{1159}
$$
とする。十分大きな $X$ で、絶対定数 $C$ により
$$
 \boxed{\quad
 \#\{X<n\le2X:\ n\bmod W_0\in\mathcal G,\ n\text{ は } b=1\text{ なら素数},
 \ n+s\text{ は全て合成数 }(s\in E)\}
 \ \ge\ \nu \frac{X}{L^b}\exp(-C e^{u/\rho_*}).
 \quad}\tag{1160}
$$
パラメータと位置の選び方について一様である。以下、$u$ は十分大きな絶対定数以上とする。それ以下では条件の上限をこの定数に上げて使える。

## 198.2　動く法の余裕

第168章の (1033) は、$\epsilon=1/100$、$\eta=1/(10v)$、$\kappa=c/v$ でも成り立つ。$c>0$ は十分小さい絶対定数。この主張に必要なのは、同章の $X^{o(1)}$ の一部を対数の固定冪で置き換えることだけである。(1034) の約数和には $1/\varphi(rm)\le 1/(\varphi(r)\varphi(m))$ を使える。$\sigma$ と滑らかな $g$ は固定できる。(1036) の最初の三項はこの変更なしでも小さい。最後の項も含む双線形和では係数 $\left|\sum_{d\mid m,\ d>U}\mu(d)\right|$ の最大値の代わりに
$$
 \sum_{m\le T}\tau(m)^2\ll T\log^3(2T)
$$
を大篩で使う。$\tau^2\le\tau_4$ と調和和から出る。$\Lambda$ は最大値が $O(L)$。よって双線形和の損失は $L^{O(1)}$。素数冪の誤差も同じであり、(1036) からの結論に必要な余裕がある。

例外的な導手 $r$ は Siegel の定理 $1-\beta_{\rm exc}\gg_\delta r^{-\delta}$ と例外の定義 $1-\beta_{\rm exc}\ll1/L$ により、任意固定 $A$ に対して結局 $r>L^A$。基本判別式の性質と素数定理より、最大素因数 $Z$ は $Z/v\to\infty$。この部分の $X$ の下限は非有効でよい。$b=0$ ではこの議論は使わない。

## 198.3　重みと追加観測

$P_1=\prod_{x<p\le Y,\ p\ne Z}p,\ K=K(W_0P_1)$、$K',\beta$ は第197章のもの。$K'=K K(Z)$ で $K(Z)=1+O(1/v)$、$K_0\asymp K\asymp v$。(1091) で $N=\lfloor L/v^5\rfloor$ とする。各 $a\in\mathcal G$ で以下の計算を行い、最後にまとめる。

$\rho,B_0,B,t_{\rm top},t_{\rm bot},a_j,w_j,t_j,\psi_j,f,f_1,K_*$ は第196.2〜3節のものとする。$\delta=t_{\rm bot}$。今度は $Z_j=-w_j Z_{\psi_j}$ とする。$J\ll v^3$、
$$
 \delta L\gg v^{99},\qquad M=\lfloor \rho/\delta\rfloor\ll L/v^{99}.
 \tag{1161}
$$
定数は $B_0$ に依存してよい。従って (1156) の範囲内である。$E_0=E_0(a)$ 上の各位置に尺度を一つ選ぶか、何も選ばない。選んだ位置の集合を $D$、尺度を $j_s$、費用を $T_D=\sum_{s\in D} t_{j_s}$ として
$$
 V=\sum_{D,(j_s)} f(T_D) U'_D\prod_{s\in D} Z_{j_s}(n+s),
 \quad
 \widetilde Y_j=\sum_{s\in E_0} U'_{\{s\}} Z_j(n+s),\quad
 \widetilde Q_j=\sum_{s\in E_0}(U'_{\{s\}} Z_j(n+s))^2.
 \tag{1162}
$$
$V^*_s$ は位置 $s$ を選択から除外し、$f$ を $f_1$ に、$U'_D$ を $U'_{D\cup\{s\}}$ に替えたもの。$n+s$ が素数なら $V=V^*_s$。$G$ は (1093) で $(0,1/(2u))$ の区間を使う。$G=1$ が素数で成り立ち、$\mathbb E G^2\ll u\beta$。$R_s=\#\{p\mid P_1:p\mid n+s\}$、$k=\lceil v^2\rceil$ とする。

各式に $1_{\mathcal G}$ を掛け、次の**非負**の観測量を比較する。
$$
 V^2,\qquad (V^*_s)^2 G(n+s)^2,\qquad V^2\widetilde Y_j^2,\qquad
 V^2\widetilde Q_j,\qquad V^2\binom{R_s}{k}.
 \tag{1163}
$$
$s\notin E_0$ に対する式は 0 とする。区間上では平均を $X^{-1}\sum_{X<n\le2X}\theta(n)^b$ で取り、剰余上では一様分布で取り、$b=1$ なら単元に制限する。各観測量の前者の値は、後者の値の $1\pm1/100$ 倍の範囲に加法誤差 $O(X^{-c/v})$ を付けたものに入る。

実際、第184.2節の展開で、大きな素因数による法は $X^{2\rho+\max(2t_{\rm top},1/u)}\le X^{1-b/2-1/u}$ 以下。第一層 $W_0$、第二層 $Y^{4N+k}$ は合わせて $X^{O(v^{-4})}$。固定した法あたりの係数絶対値の総和は
$$
 \le\exp(O(L/v^{20}+(4N+k)v+(M+1)v^3))=X^{o(1/v)} .
$$
これは第一層の剰余集合の列挙、第二層の約数と剰余の列挙、第三層の各約数の素因数の割当てと位置・尺度選択を全て含む。$b=1$ では第198.2節、$b=0$ は法の個数を掛けて区間の端点を処理すればよい。

剰余上で、全ての $U'$ を $U$ に変える誤差は $\ll\nu e^{-N/3}$。第182.3節で、合併で見た位置数が $O(M+1)$、各項の第三層の絶対平均と項数を合わせ $\exp(O((M+1)v))$、余分な二項係数も $Y^k$ 以下だからである。$\nu\ge1/W_0$ なので、以上の二種の加法誤差は合わせても $o(\nu L^{-D'})$ である。ここで $D'$ は任意の固定正数。

## 198.4　平均の主項

第一・第二層を固定し、$I\subset E_0$ は第二層を生き残った集合とする。第三層では
$$
 u_*=\sum_j \mathbb E Z_j^2\ll\frac{\beta}{B^2\delta},
 \qquad A=(1+u_*)^{|I|},\qquad
 A_0=\mathbb E_{0,1}1_{\mathcal G} A\ge\nu .
 \tag{1164}
$$
ここで一位置の平均は単元条件なし、$\mathbb E_{0,1}$ は起点の種別に応じた第一、第二層の平均である。$A$ で偏らせても、各 $a\in\mathcal G$ で
$$
 \Pr_A(\beta |I|>u+C_0)\ll v^{-10},\qquad
 \beta |I|\ll u
 \tag{1165}
$$
が成り立つ。第二の式は常に成り立つ。実際 $p\mid P_1$ の変更で動く位置は $O(1+Lv^3/x)\ll v^{23}$。$\log A$ の変化は $\ll v^{-70}$。従って第182.2節と同じく、各許容剰余の条件付き確率は $(p-b)^{-1}(1+O(v^{-70}))$。一位置の残存確率は一様値 $K_0/K$ の $1+O(v^{-60})$ 倍以内。$b=1$ で $p\mid s$ のときは除外がないが、そのような $p$ は一位置で高々一つであり、$p\nmid s$ の場合の $1/(p-1)$ と $1/p$ の差の総和は $O(1/x)$。二位置の同時確率も差を割る $p$ を一つ許して同様である。従って $\mathbb E_A(\beta|I|)\le u K(Z)(1+O(v^{-60}))\le u+O(1)$、分散は $O(\beta u+v^{-60}u^2)$。これで (1165) が出る。また
$$
 \mathbb E_A\binom{R_s}{k}
 \le \frac1{k!}\left(\sum_{p\mid P_1}\frac2{p-1}\right)^k
 \ll \exp(-v^2\log v).
 \tag{1166}
$$

独立位置での対角計算で、一位置の費用は、$0,t_j$ を重み $1,\mathbb E Z_j^2$ で独立に引いて得る。費用和を $T$ とする。$\beta |I|\le u+C_0$ のとき (1156) から
$$
 \mathbb E_* T\le u/B+O(u/B^2),\qquad
 \operatorname{Var}_* T\ll1/u^2 .
$$
よって $K_*$ を十分大きく、次いで $B_0$ を十分大きく固定すれば、第196.3節と同じく $\mathbb E_* f(T)^2\ge9/10$。(1158) を使い、$\mathcal L$ を区間上の $\theta^b$ 付き平均として
$$
 \mathcal L(1_{\mathcal G}V^2)\ge 0.8 A_0,\qquad
 \mathcal L\left(1_{\mathcal G}\sum_{s\in E_0}(V^*_s)^2G(n+s)^2\right)
 \le 0.1 A_0 .
 \tag{1167}
$$
後者は $s\in I$ のときだけ、(1151) から独立計算の上界 $A\cdot C u\beta/(K_* B)^2$ が出る。$\beta |I|\ll u$ で一様に小さい。一位置の二項係数付きの観測では、第二層まで固定してから (1158) を使い、その上界 $(1+O(L^{-40}))A$ に二項係数を掛けて (1166) で平均する。従っていずれかの $s\in E_0$ で $R_s\ge k$ となる区間上の質量は $o(A_0)$ である。

## 198.5　積表示を回復する

$\widetilde Q'=\sum_{s\in E_0}(\sum_j |U'_{\{s\}} Z_j(n+s)|)^2$ と置く。次が区間上で成り立つ。
$$
 \mathcal L\left(1_{\mathcal G}V^2\left(\sum_j |\widetilde Y_j|+\widetilde Q'\right)\right)
 \ll A_0/(u\delta).\tag{1168}
$$
(1163) の二つの二次観測を使う。$U$ に置き換えた後の独立計算は第196.4節で $u$ を $\beta |I|\ll u$、$b_j,s_j$ を $(\mathbb E Z_j^2/\beta)^{1/2},(\mathbb E Z_j^4/\beta)^{1/4}$ にした上界となる。これは各挿入位置で二、三、四個の積の期待値に Hölder を使い、各位置あたり $\beta$ を括り出したものである。挿入を受けない位置の和は $A$ 以下である。(1156) により (1153) がそのまま使える。(1158) の加法誤差も位置対を全部足して $O(AL^{-36})$ 以内で済む。第一、第二層を平均し、区間に移した上で三角不等式と Cauchy–Schwarz を使えば (1168) が従う。

全ての $R_s<k$ なら $|D|\le M$ の各 $D$ に対して $Mk<N$ より $U'_D=U_D$ が点ごとに成立する。従って $V$ は実際に
$$
 \prod_{s\in E_0}\left(1+U_{\{s\}}\sum_j z_j Z_j(n+s)\right)
$$
の各係数に、対応する費用で $f$ を掛けて足した値である。$(1167)$ と (1166) の帰結、(1168) と Markov により $0.4 A_0$ 以上の質量を保って、全位置が合成数、全ての $R_s<k$、$\sum_j|\widetilde Y_j|+\widetilde Q'\ll1/(u\delta)$ に制限できる。そこで第196.5節の単位円評価から
$$
 V^2\le\exp\big(O(J\log(1+M)+1/(u\delta))\big)
 \le\exp(C e^{u/\rho_*}).
$$
$A_0\ge\nu$、$\theta(n)\le L+1$ を使って (1160) が従う。$\square$
