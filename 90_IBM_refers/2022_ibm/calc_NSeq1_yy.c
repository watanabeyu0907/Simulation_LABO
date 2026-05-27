void calc_NSeq1_yy(coord **uu1, coord **uu2, double **ppp, coord **adv)
{
	int ii, jj;
	int para_ny_1 = para.ny+1;
	int para_nx_2 = para.nx+2;

	coord adv1, adv2;
	double pd;
	
	
	// ( 1-b ) y vel
	#ifdef _OPENMP
	#pragma omp parallel for simd\
	default(none) \
	private(ii, jj) \
	private(adv1, adv2, pd) \
	shared(para_nx_2, para_ny_1) \
	shared(para, uu1, uu2, ppp, adv)
	#endif
	for(jj=2; jj<para_ny_1; jj++)
	for(ii=2; ii<para_nx_2; ii++){
				  
		pd = -1.0*para.idy*
					(ppp[jj+1][ii  ]
					-ppp[jj  ][ii  ]);
		
		adv1.xx = +(uu1[jj  ][ii-1].xx+uu1[jj+1][ii-1].xx)
				  *(uu1[jj  ][ii-1].yy+uu1[jj  ][ii  ].yy)
				  *0.25*para.idx
				  -(uu1[jj  ][ii  ].xx+uu1[jj+1][ii  ].xx)
				  *(uu1[jj  ][ii  ].yy+uu1[jj  ][ii+1].yy)
				  *0.25*para.idx;
				  
		adv1.yy = +(uu1[jj-1][ii  ].yy+uu1[jj  ][ii  ].yy)
				  *(uu1[jj-1][ii  ].yy+uu1[jj  ][ii  ].yy)
				  *0.25*para.idy
				  -(uu1[jj  ][ii  ].yy+uu1[jj+1][ii  ].yy)
				  *(uu1[jj  ][ii  ].yy+uu1[jj+1][ii  ].yy)
				  *0.25*para.idy;		
		
		adv2.xx = +(uu2[jj  ][ii-1].xx+uu2[jj+1][ii-1].xx)
				  *(uu2[jj  ][ii-1].yy+uu2[jj  ][ii  ].yy)
				  *0.25*para.idx
				  -(uu2[jj  ][ii  ].xx+uu2[jj+1][ii  ].xx)
				  *(uu2[jj  ][ii  ].yy+uu2[jj  ][ii+1].yy)
				  *0.25*para.idx;
				  
		adv2.yy = +(uu2[jj-1][ii  ].yy+uu2[jj  ][ii  ].yy)
				  *(uu2[jj-1][ii  ].yy+uu2[jj  ][ii  ].yy)
				  *0.25*para.idy
				  -(uu2[jj  ][ii  ].yy+uu2[jj+1][ii  ].yy)
				  *(uu2[jj  ][ii  ].yy+uu2[jj+1][ii  ].yy)
				  *0.25*para.idy;				  
				  
		
		adv[jj][ii].yy =-0.5*adv1.xx
						-0.5*adv1.yy
						+1.5*adv2.xx
						+1.5*adv2.yy
						+pd;
						
	}

}

