# 235　二因子を含む側と増幅に使う素数

第234章の (1309) について、$N$ が $Q$ より長く、$\beta$ に二因子がある場合を扱う。

## 235.1　結論

$N=UV,\ MN\asymp X,\ Q=X^x,\ U=X^u,\ V=X^v,\ \nu=u+v$ とする。$\beta=\gamma*\lambda$、畳み込みの因子は $U,V$ の二進区間に台を持ち、係数の絶対値は $\prec1$。$\alpha$ は (1309) と同じ。以下 $0<u,v<.49,\ .49<x<.53,\ x<\nu<.63$ とし、厳密不等号には固定の正の余裕があるものとする。

**補題235**　次のいずれかが成立すれば (1309) が成立する。$\sigma>0$ は各不等号の余裕に比べて十分小さいものとする。
$$
 \begin{array}{ll}
 {\rm I}. & 2u+3v<1+x,\qquad 4u+2v+\max(u,v)<2 .\\[2pt]
 {\rm II}.&
 \min(u,v)>\nu-x,\quad 3v<1+x,\quad 1+\nu> 2- x,\quad
                     u<.5,\quad v<1-x,\\
 &\nu<\min(2-2x,\ 153/224-x/7,\ 121/192,\ 89/160+x/5),\\
 &v+2u<57/64,\qquad v+4u<57/32-x .
 \end{array}
 \tag{1315}
$$
I は第228.3節の、II は M Proposition 8.3 の使い方に対応する。$u$ は M での $L$ の指数、$v$ は $K$ の指数である。

## 235.2　二乗和の零周波数

I では $E=1$、補助変数 $e$ は 1 のみ。II では $\eta>0$ を余裕に応じて小さく固定し、
$$
 E=X^\eta\max(1,U V^2/X),\qquad \mathcal E=\{e\sim E:e\text{ は素数}\}.
 \tag{1316}
$$
$\sigma$ は $\eta$ に比べても十分小さく選ぶ。$QE<N$ に冪の余裕がある。$\#\mathcal E\gg E/\log X$。II では $e\in\mathcal E$ について平均を挿入し $(e,qn)=1$ を課す。除いた部分は (1312) により $\prec XS/E$、各 $qn$ のこの範囲の素因数は $\prec1$ 個である。

各 $e$ で $n$ を $e$ に関する類 $b$ に分け、$q,e,b,m$ で Cauchy–Schwarz を使う。$q,m$ の二進区間を覆う滑らかな固定非負関数 $w,f$ を使い、
$$
 \sum_e\sum_{(q,ae)=1}w(q/Q)\sum_{b\bmod e}^*\sum_m f(m/M)
 \left|\sum_{n\equiv b\bmod e}\beta_n W_q(mn)\right|^2
 \ll \frac{MN^2}Q X^{-c_1}
 \tag{1317}
$$
で十分である。$q$ にあった任意の追加条件はここで外す。特に平方因子を許す。

変数 $m$ の Poisson 変換で定数項は
$$
 M\widehat f(0)\sum_e\sum_{(q,ae)=1}\frac{w(q/Q)}{q\varphi(q)}
 \sum_{b\bmod e}^* \sum_{\chi\bmod q,\ {\rm cond}(\chi)>S}
            \left|\sum_{n\equiv b\bmod e}\beta_n\chi(n)\right|^2 .
$$
$q=t j,\ t\sim T>S/2$ が導手とする。$j,e,b$ を固定し、$1_{(n,j)=1}$ を係数に含める。原始指標に対する大篩で、$t/\varphi(t)$ を掛けた指標二乗和は
$$
 \ll (T^2+N/e)\sum_{n\equiv b\bmod e}|\beta_n|^2 .
$$
実際、Gauss 和で通常の加法的大篩に戻すとき、$n=b+e z$ により各既約分数 $h/t$ の分子は $eh$ となり、$(e,t)=1$ により分離は保たれる。$b,e,j$ で足して (1317) の $MN^2/Q$ で割った量は $\prec S^{-1}+QE/N$ となる。ここで $\sum_j 1/\varphi(j)\prec1$。

## 235.3　射影の非零周波数

二乗を開いて現れる $n,n'$ は $n\equiv n'\bmod e$。各 $e$ に対し $\ll N^2/E$ 組。$P_q$ どうしでは、原始指標を出して $(m,q)=1$ を Möbius 反転すると、各和は周期 $[t_1,t_2]$ の関数の倍数上の和である。$t_i\le S$ だから積分主項からの誤差は一つの約数につき $O(S^2)$ 以下。$P_q$ 二つの係数の絶対値和も入れて (1317) の規格化後 $\prec S^4/M$。

$\Delta_q(mn)$ と $P_q(mn')$ の交差項を考える。$(n n',q)=1$ とし、$m$ は $a\bar n\bmod q$ に決まるので後者は $P_q(a\bar n n')$。$0<|h|\le H=X^\sigma Q/M$ の Poisson 項で $e_q(ah\bar n)$ を $e_n(-ah\bar q)$ としてよい。誤差は位相当たり $\ll X^{-1+2\sigma}$。導手 $t\le S$ ごとに $t\mid q$ とし $P_q$ の原始指標を出せば、その値は $q$ に依存しない。第228.3節と同じく和
$$
 \sum_{\substack{q\equiv0\bmod t\\(q,aenn')=1}}
       \frac{Mw(q/Q)\widehat f(hM/q)}{q\varphi(q)}
       e_n(-ah\bar q)
 \prec \frac M{Q^2}\left(\sqrt N\sqrt{(ah,n)}+\frac{Q(ah,n)}N\right)
$$
を使える。$q/\varphi(q)$ の約数和、単元条件の反転、部分和分の後は法 $n$ の逆数和の完成と Weil の評価である。固定 $h$ で $\sum_{n\asymp N}(ah,n)\prec N$。全てを足し、(1317) で規格化した寄与は
$\prec S^2(H/Q)(\sqrt N+Q/N)$。$\nu<.63<2/3$ だから小さい。

## 235.4　大きな公約数の取り除き

残りは $\Delta\Delta$ の非零周波数である。変換前の和と定数項で別々に小さいところを取り除く。$q\mid mn-a$、$n\equiv n'\bmod q e$ が成り立つ。$g=(n,n')$ とし $(g,qe)=1$。$n=n'$ の場合の規格化後の寄与は $\prec EQ/N$。これを外す。差を $n'-n=g q e r_0$ と書く。$j_0$ を $|r_0|$ のうち $g$ の素因数だけからなる最大約数とする。$B=X^{10\sigma}$ とし
$$
 g>B,\qquad j_0>B,\qquad e\mid r_0\quad\text{（最後は II のみ）}
 \tag{1318}
$$
のどれかがあれば外す。実際、各 $n$ に対し $g\mid n$、可能な $j_0$ は $\prec1$ 個である。後者は任意の $\epsilon>0$ で $X^\epsilon\prod_{p\mid g}(1-p^{-\epsilon})^{-1}\prec X^\epsilon$ から従う。各 $n,m$ に対して $q$ は $\prec1$ 通り。$n'$ の候補は
$$
 \ll N/(g Q E j_0)+1
$$
で、最後の場合は $\ll N/(Q E^2)+1$ でもある。$m$ の和を $O(M/q)$ とする定数項には $q$ について直接足せばよい。従って規格化後 $\prec 1/B+QE/N$、II はさらに $1/E$ が加わる。

II の $\Delta\Delta$ の項では $q$ が $e$ の倍数になることもここから許す。このときも $n'\equiv n\bmod q e$ を課した和だけを加える。$m,n$ を固定すると $q\mid mn-a,\ e\mid q$ の組は $\prec1$ 通りで $n'$ は $\ll N/(QE)+1$ 通り。定数周波数では $e$ の倍数の $q$ は $\ll Q/E$ 個。どちらも規格化後 $\prec 1/E+Q/N$。これで $q$ を消した後の制約が簡単になる。

## 235.5　相反公式

$n=g b$ とし、$n'$ の畳み込みを開いて $n'=(g_1 i)(g_2 z)$、$g_1g_2=g$、$(i,g_2)=1$ と書く。第一因子と $g$ の最大公約数を $g_1$ に取る。$i\sim U/g_1,\ z\sim V/g_2$。$g=(n,n')$ は $(b,iz)=1$ と同値である。$q=(iz-b)/(e r_0)>0$ として $q$ を消す。$0<|r_0|\ll N/(QE)$。Poisson 項の相反公式の微小な因子は第235.3節と同じく外す。ここでも誤差は無視できる。例えば非零項の絶対値和を規格化しても $\prec H$ である。

$h_0$ を $g$ のうち $iz$ と素因数を共有する素数冪の全ての積とし、$l=g/h_0$。符号を $h$ に含めて位相は
$$
 e_{n}(ah\bar q)=
 e_{lb}(ah e r_0\overline{h_0 iz})
 e_l(ah\overline{h_0 q iz}) e_{h_0}(ah\overline{lbq}).
 \tag{1319}
$$
実際 $(h_0,lb)=1$、$q e r_0=iz-b$ を使うと
$\bar q\equiv e r_0\overline{iz}+b\overline{q iz}\pmod {lb}$ となる。

$(q,a)=1$ を $d\mid(q,a)$ で反転し、$|r_0|d=j k$ で $j$ は $g$ の素因数だけからなる最大約数、$(k,g)=1$ とする。$j\le B |a|$。$e$ が素数なら $e>|a|B$、$(e,k)=1$。$g,g_1,g_2,h_0,j_0,d,j$、$r_0$ の符号を先に固定する。$i,e$ は法 $g j$、$h$ は法 $g$ の類に分ける。これまでの固定の総費用は $X^{O(\sigma)}$。$b,z,k$ の各組で、この分割により
* $iz\equiv b\bmod j$、$q$ の法 $g$ での値、$(q,g)=1$、
* $(i,g_2)=1$、$h_0$ の定義、(1319) の最後の二因子

を外側だけで扱える。ここで $q$ の法 $g$ での値は $iz-b$ から $j_0$ を先に割り、残りの単元を逆にして求める。残る $iz\equiv b\bmod k e$ と $(b,iz)=1$ から $(k e,biz)=1$。$(q,b)=1$ は $q\mid iz-b$ から自動的である。$c=lb,\ D'=h_0 z$ と置くと、$i$ の係数を除いた中心部分は
$$
 D' i\equiv h_0\bar l c\bmod k e,\qquad
 (D'i,c)=1,\qquad e_c(A h k e\overline{D'i}),\qquad
 A=\pm a j/d\in\mathbb Z,\quad 1\le |A|\le X^{O(\sigma)} .
 \tag{1320}
$$
$(D'i,c)=1$ のうち $(iz,l)=1$ は固定した条件で保証されている。

$q$ から来る重み $w(q/Q)(Q/q)\widehat f(hM/q)$ は $i,e,h$ の部分和分と Fourier 積分で切り離せる。固定した $b,z,k$ ごとに、$q\asymp Q$ 上で $i$ の長さは $O(|r_0|EQ/z)$。この長さ、$E$、および $|h|$ の二進長で各変数を規格化すれば混合導関数は一様有界。長さが 1 未満のときも連続積分の全変動でよい。第228.4節の区間 Fourier 表示を三変数に使うと、$e,i,h$ だけに依存する係数 $|\xi(h,e,i)|\prec1$ と外側だけの係数に分けられ、費用は $\prec1$。従って $k$ の二進区間ごとに Cauchy–Schwarz を $b,z,k$ に重み $1/k$ で使うと、この非零部分の二乗は
$$
 \prec X^{O(\sigma)}(M/Q)^2 N V\,\mathcal B,\qquad
 \mathcal B=\sum_{c\asymp C}\sum_{\substack{D'\asymp D\\(D',c)=1}}
   \sum_{\substack{k\sim K\\(k,cg)=1}}k
   \left|\sum_{\substack{e\in\mathcal E,\ (e,ckg)=1\\ h\sim H',\ i\asymp I\\
     D'i\equiv h_0\bar l c\bmod ke,\ (i,kec)=1}}
   \xi(h,e,i)\, e_c(Ahke\overline{D'i})\right|^2 ,
 \tag{1321}
$$
ここで $C\asymp N/h_0,\ D\asymp h_0 V/g_2,\ I\asymp U/g_1,\ K\ll |a|N/(QE),\ H'\le H$。外側だけの制限の一部を非負性で外した。従って $\mathcal B$ が $N^3/V=U^3 V^2$ より固定冪だけ小さければよい。

## 235.6　I の終了

$e=1$ のときは第228.4節の (1288) の直後と同じである。$i$ が特定の単元類に入る条件を全単元類に関する二乗和に替えるので、$h_0\bar l$ は消える。$H K\prec X^{O(\sigma)} N^2/X$、$U V^2<X$ は $2u+3v<1+x$ と $x<\nu$ から余裕を持って従う。従って $H K<I$ に余裕がある。(1282) の各変数の $X^{O(\sigma)}$ 倍を許すと、$\mathcal B/(U^3 V^2)$ は
$$
 \prec X^{O(\sigma)}
 \left( \frac{U^2 V^3}{XQ}+\frac{U^2 V\sqrt{U+V}}{X}\right) .
$$
(1315) の I により結論を得る。

## 235.7　II の終了

(1321) には M Lemma 18.8 の次の軽微な拡張を用いる。$ke$ と互いに素の固定した分数 $h_0/l$ を合同の右辺に掛けてよい。実際、同論文 Lemma 18.5 の証明で、二乗後の $D'$ に関する二つの合同が両方とも $h_0/l$ 倍される。両立条件 $i_1\equiv i_2\bmod k(e_1,e_2)$ は同じで、対角の個数評価は変わらない。非対角の Poisson 和の表示では $\mu$ が法 $k[e_1,e_2]$ でこの定数倍になるだけで、$c$ に依存しない。$S(r,\ell;c)$ の $r$ は変わらず、定数項にも影響がない。以後の $\ell$ の位相には任意の位相の上限を使っている。$k,e$ に付いた $g$ との単元条件は、この操作後に非負な評価式で外せる。$A$ による変化も第229.1節の M §18 の点検と同じであり、$X^{O(\sigma)}$ の費用で済む。原論文 Lemma 18.5 の仮定 $H'\le I\le C$ もここでは成立する。実際 $H/I\prec X^{O(\sigma)} QV/X$。

具体的には $X^{O(\sigma)}$ を省略し、
$$
\begin{aligned}
 \mathcal B\prec{}& CDHKI+CEHK^2 I+DH^2 I^2+DH^2 K I\\
 &+(E K^2+E I^3+H K^2)^{1/2}(E^3 H^2 K I^2)^{1/2}
       (1+CD I/(EHK))^{7/64}(CD I+EHK)^{1/2}\\
 &+(E K^2+E I^2+H K^2)^{1/2}(C^2 E^3 H^2 K^2 I^2)^{1/2}
       (1+CD I/(EHK))^{7/64}.
\end{aligned}
$$
各項で $K,H$ の上限を入れてよい。$(1+CD I/(EHK))^{7/64}$ は他の因子の正の次数で吸収される。$K=N/(QE),\ H=QN/X,\ C=N,\ I=U,\ D=V$ を代入する。$K<U,\ K<V,\ HK^2<E U^3$ は (1315) により従う。第一行の比は $\ll U V^2/(EX)+Q^2UV/X^2$。下の二行を $U^3 V^2$ で割って二乗するとそれぞれ
$$
 \ll X^{7/32}\frac{Q V U^4 E^3}{X^2},\qquad
 \ll X^{7/32}\left(\frac{V^2U^4 E^2}{X^2}
                           +\frac{V^5 U^5}{E Q X^3}\right).
$$
ここでは下の二行の和の評価に $\ll$ を用いた式の右辺は、各行を個別に割って二乗した上界である。$E$ に (1316) を入れ、$\eta$ を十分小さく選ぶと、それぞれ (1315) の II の冪の余裕があり、最初の項 $U V^2/(EX)$ は $\le X^{-\eta}$。これで (1317) を得て補題が成立した。$\square$
