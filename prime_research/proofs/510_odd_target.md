# 510　奇数次の主項を三点と二点だけから作る

## 510.1　問い

長さ $h$ の整数区間にある $j$ 個の指定位置の重みを、Hardy–Littlewood の特異級数 $\mathfrak S$ とする。空集合の重みは 1 とする。この章からは特に断らなければ **$q=1$、素数組予想を使わない**。$h$ は正整数。$[h]=\{1,\ldots,h\}$ とおく。
$$
 \begin{split}
 \mathfrak S_0(D)&=\sum_{E\subseteq D}(-1)^{|D|-|E|}\mathfrak S(E),\\
 R_j(h)&=\sum_{i_1,\ldots,i_j\in[h]}^*
            \mathfrak S_0(\{i_1,\ldots,i_j\}),\\
 M_j(h)&=\sum_{i_1,\ldots,i_j\in[h]}^*
            \mathfrak S(\{i_1,\ldots,i_j\}),\\
 \sum_{j\ge1} K_j(h)\frac{u^j}{j!}
      &=\log\left(\sum_{j=0}^h M_j(h)\frac{u^j}{j!}\right).
 \end{split}\tag{2223}
$$
星印は互いに異なるものを順序付きで数える。$M_0=R_0=1$。対数は形式的でよい。$K_j$ は階乗累積量に相当する。第502章の記号とはこの章から設定を変えた。

**定理案510。** 固定した $j$ について、ある $\delta_j>0$ があって
$$
 \begin{array}{ll}
 K_j(h)\ll_j h^{j/2-\delta_j}& (j\ge4,\ j\ {\rm 偶数}),\\
 K_j(h)\ll_j h^{(j-1)/2-\delta_j}& (j\ge5,\ j\ {\rm 奇数}).
 \end{array}\tag{2224}
$$
特に $\mu_{2k}=(2k)!/(2^k k!)$、$\mu_0=1$ として、$k\ge2$ では、ある $\eta_k>0$ に対し
$$
 R_{2k+1}(h)=\binom{2k+1}3 \mu_{2k-2}R_3(h)R_2(h)^{k-1}
                 +O_k\!\left(h^{k-\eta_k}\right).
 \tag{2225}
$$

既存の三次評価を用いれば $k\ge1$ で
$$
 \boxed{\displaystyle R_{2k+1}(h)\sim
   (-1)^{k-1}\frac34(2k+1)k\mu_{2k}\, h^k(\log h)^{k+1}.}
 \tag{2226}
$$

## 510.2　何との比較か

- Montgomery–Soundararajan, *Primes in short intervals* は偶数次の主項と、奇数次にも使える冪の節約を与えた。
- [Bloom–Kuperberg](https://arxiv.org/abs/2312.09021) 第2、4定理は奇数次で $h^{(j-1)/2}$ に対数の冪を掛けた上界を与えた。以下の分母の分割は特に同論文 §2.3–2.4 に依拠する。
- [de la Bretèche](https://arxiv.org/abs/2410.02480v2) 第1.1定理は
$$
 R_3(h)=\frac94 h(\log h)^2
             \left(1+O\left(\frac{(\log\log h)^{12}}{\log h}\right)\right).
 \tag{2227}
$$
ここでは **v2 の $9/4$** を使う。上の Bloom–Kuperberg v2 の紹介文には $9/2$ とあるので注意する。(2226) は de la Bretèche 予想1.2 の式であり、予想自体はその論文による。

ここで試みるのは、分数の和が整数となる関係のうち、それ以上分割できない奇数個の関係に限ってさらに冪を節約することである。大きな共通分母を持つ二つの分数を先に足す操作と、分割を選び直したときの等号条件を組み合わせる。続いて、等しい位置を除く操作を対数の展開に入れ、分母を多項式の範囲に制限する。どの素数の位置も個別には入力しない。通常の素数の短区間での主張には別途、特異級数との対応が必要である。
