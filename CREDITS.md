# Credits

The question answered here is Open Problem 10.4(1) in A. S. Bandeira, *Ten lectures and forty-two open problems in
the mathematics of data science*, lecture notes, MIT 18.S096, Fall 2015.

The paper rests on the following work.

- A. S. Bandeira, M. Charikar, A. Singer and A. Zhu, *Multireference alignment using semidefinite programming*,
  arXiv:1308.5256 (2013): the quasi maximum likelihood formulation of multireference alignment studied here.
- A. Mulgund, *Stochastic domination of Gaussian maxima: a resolution of the weak simplex conjecture*,
  arXiv:2607.14087v4 (2026), Corollary 2.7: the Gaussian maximum inequality and its equality case, which reduce the
  population problem to a mean-width maximization.
- M. Su, K. Yang, H. Xu and C.-L. I, *The equality cases of the weak simplex conjecture*, arXiv:2608.19093 (2026),
  Corollary 4: the equality case, obtained independently in the language of mean width.
- L. Devilliers, S. Allassonnière, A. Trouvé and X. Pennec, *Inconsistency of template estimation by minimizing of
  the variance/pre-variance in the quotient space*, arXiv:1706.10125 (2017): inconsistency of Fréchet-mean template
  estimation in the quotient space, with a bias asymptotically linear in the noise level.
- V. Shahverdi, E. Ström and J. Andén, *Moment constraints and phase recovery for multireference alignment*,
  arXiv:2409.04868 (2024): related work on phase recovery in multireference alignment.

The certificate uses only exact rational and decimal arithmetic from the Python standard library. The two
floating-point checks use mpmath (F. Johansson and others) and NumPy.
