void boundary_ta(int ii, int jj, int kk, double ***taa, coord ***tax)
{
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	#ifdef _OPENMP
	#pragma omp parallel for default(none) private(jj) shared(kk, para, para_ny_2, taa, tax)
	#endif
	for(jj=2; jj<para_ny_2; jj++){
		taa[kk][jj][        0] += taa[kk][jj][        3];
		taa[kk][jj][        3]  = taa[kk][jj][        0];
		taa[kk][jj][        1] += taa[kk][jj][        2];
		taa[kk][jj][        2]  = taa[kk][jj][        1];
		taa[kk][jj][para.nx+2] += taa[kk][jj][para.nx+1];
		taa[kk][jj][para.nx+1]  = taa[kk][jj][para.nx+2];
		taa[kk][jj][para.nx+3] += taa[kk][jj][para.nx  ];
		taa[kk][jj][para.nx  ]  = taa[kk][jj][para.nx+3];
		
		tax[kk][jj][        0].xx += tax[kk][jj][        2].xx;
		tax[kk][jj][        2].xx  = tax[kk][jj][        0].xx;
		tax[kk][jj][        1].xx += tax[kk][jj][        1].xx;
		tax[kk][jj][para.nx+1].xx += tax[kk][jj][para.nx+1].xx;
		tax[kk][jj][para.nx+2].xx += tax[kk][jj][para.nx  ].xx;
		tax[kk][jj][para.nx  ].xx  = tax[kk][jj][para.nx+2].xx;
		tax[kk][jj][para.nx+3].xx += tax[kk][jj][para.nx-1].xx;
		tax[kk][jj][para.nx-1].xx  = tax[kk][jj][para.nx+3].xx;
		
		tax[kk][jj][        0].yy += tax[kk][jj][        3].yy;
		tax[kk][jj][        3].yy  = tax[kk][jj][        0].yy;
		tax[kk][jj][        1].yy += tax[kk][jj][        2].yy;
		tax[kk][jj][        2].yy  = tax[kk][jj][        1].yy;
		tax[kk][jj][para.nx+2].yy += tax[kk][jj][para.nx+1].yy;
		tax[kk][jj][para.nx+1].yy  = tax[kk][jj][para.nx+2].yy;
		tax[kk][jj][para.nx+3].yy += tax[kk][jj][para.nx  ].yy;
		tax[kk][jj][para.nx  ].yy  = tax[kk][jj][para.nx+3].yy;
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for default(none) private(ii) shared(kk, para, para_nx_2, taa, tax)
	#endif
	for(ii=2; ii<para_nx_2; ii++){
		taa[kk][        0][ii] += taa[kk][        3][ii];
		taa[kk][        3][ii]  = taa[kk][        0][ii];
		taa[kk][        1][ii] += taa[kk][        2][ii];
		taa[kk][        2][ii]  = taa[kk][        1][ii];
		taa[kk][para.ny+2][ii] += taa[kk][para.ny+1][ii];
		taa[kk][para.ny+1][ii]  = taa[kk][para.ny+2][ii];
		taa[kk][para.ny+3][ii] += taa[kk][para.ny  ][ii];		
		taa[kk][para.ny  ][ii]  = taa[kk][para.ny+3][ii];
		
		tax[kk][        0][ii].xx += tax[kk][        3][ii].xx;
		tax[kk][        3][ii].xx  = tax[kk][        0][ii].xx;
		tax[kk][        1][ii].xx += tax[kk][        2][ii].xx;
		tax[kk][        2][ii].xx  = tax[kk][        1][ii].xx;
		tax[kk][para.ny+2][ii].xx += tax[kk][para.ny+1][ii].xx;
		tax[kk][para.ny+1][ii].xx  = tax[kk][para.ny+2][ii].xx;
		tax[kk][para.ny+3][ii].xx += tax[kk][para.ny  ][ii].xx;
		tax[kk][para.ny  ][ii].xx  = tax[kk][para.ny+3][ii].xx;

		tax[kk][        0][ii].yy += tax[kk][        2][ii].yy;
		tax[kk][        2][ii].yy  = tax[kk][        0][ii].yy;
		tax[kk][        1][ii].yy += tax[kk][        1][ii].yy;
		tax[kk][para.ny+1][ii].yy += tax[kk][para.ny+1][ii].yy;
		tax[kk][para.ny+2][ii].yy += tax[kk][para.ny  ][ii].yy;
		tax[kk][para.ny  ][ii].yy  = tax[kk][para.ny+2][ii].yy;
		tax[kk][para.ny+3][ii].yy += tax[kk][para.ny-1][ii].yy;
		tax[kk][para.ny-1][ii].yy  = tax[kk][para.ny+3][ii].yy;
	}
	
}

