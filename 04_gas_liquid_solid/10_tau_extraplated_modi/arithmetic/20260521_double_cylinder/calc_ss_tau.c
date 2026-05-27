void calc_ss_tau(coord *uu, double **phit, tensor *ss, tensor *tau)
{
	int ii, jj;
	int ex, ey;
	double ph, mu, mu1, mu2;

	ex = para.nx+3;
	ey = para.ny+3;
	mu1 = para.mu1;
	mu2 = para.mu2;

	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, ph, mu) \
	shared(ex, ey, uu, phit, ss, tau, mu1, mu2, para)
	#endif
	for(jj=1; jj<ey; jj++){
	for(ii=1; ii<ex; ii++){
		ss->xx[jj][ii] =+(-uu->xx[jj  ][ii-1]
						  +uu->xx[jj  ][ii  ])*2.0*para.idx;
		ss->xy[jj][ii] =+(-uu->yy[jj  ][ii-1] -uu->yy[jj-1][ii-1]
						  +uu->yy[jj  ][ii+1] +uu->yy[jj-1][ii+1])*0.25*para.idx
						+(-uu->xx[jj-1][ii  ] -uu->xx[jj-1][ii-1]
						  +uu->xx[jj+1][ii  ] +uu->xx[jj+1][ii-1])*0.25*para.idy;
		ss->yx[jj][ii] = ss->xy[jj][ii];
		ss->yy[jj][ii] =+(-uu->yy[jj-1][ii  ]
					      +uu->yy[jj  ][ii  ])*2.0*para.idy;

		ph = phit[jj  ][ii  ];
		ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
		mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
		tau->xx[jj][ii] = mu * ss->xx[jj][ii];
		tau->xy[jj][ii] = mu * ss->xy[jj][ii];
		tau->yx[jj][ii] = mu * ss->yx[jj][ii];
		tau->yy[jj][ii] = mu * ss->yy[jj][ii];
	}
	}
}


