void calc_tau2(double **phit, tensor *sse, tensor *tau)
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
	shared(ex, ey, phit, sse, tau, mu1, mu2, para)
	#endif
	for(jj=1; jj<ey; jj++){
	for(ii=1; ii<ex; ii++){
		ph = phit[jj  ][ii  ];
		ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
		mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
		tau->xx[jj][ii] = mu * sse->xx[jj][ii];
		tau->xy[jj][ii] = mu * sse->xy[jj][ii];
		tau->yx[jj][ii] = mu * sse->yx[jj][ii];
		tau->yy[jj][ii] = mu * sse->yy[jj][ii];
	}
	}
}


