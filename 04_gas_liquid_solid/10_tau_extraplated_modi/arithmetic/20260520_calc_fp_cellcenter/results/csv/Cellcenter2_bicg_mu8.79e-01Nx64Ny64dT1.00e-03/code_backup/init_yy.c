void init_yy(dem_fnc *dem, coord1 *yyy)
{
	int ii, jj;
	int kk, ll;
	
	int numx;
	double aa;
	// double rand1, rand2;
	
	double dis;
	int err;
	
	// rand1 = 0.0;
	// rand2 = 0.0;
	
	
	for(kk=0; kk<para.np; kk++){
		if(para.np==1){
			
			yyy->xx[kk] = 0.0;
			yyy->yy[kk] = 0.0;	
			// yyy->yy[kk] = para.ly*(3.0/10.0-1.0/5.0*0.0165);
			printf("init_yy\n yy3_xx:%3.9f, yy3_yy:%3.9f \n", yyy->xx[0],  yyy->yy[0]);	

		}
		else{
			printf("para.np: %d", para.np);

		}
	}
	puts("");
	puts("  particle position OK");
	puts("");
	printf("yy3_xx:%3.9f, yy3_yy:%3.9f \n", yyy->xx[0],  yyy->yy[0]);	
	}

