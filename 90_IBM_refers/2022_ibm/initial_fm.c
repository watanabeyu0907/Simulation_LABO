void initial_fm(dem_fnc *dem)
{
	int kk, ll;
	int para_np_4 = para.np+4;
	
	#ifdef _OPENMP
	#pragma omp parallel for
	#endif
	for(kk=0; kk<para_np_4; kk++){
		
		dem[kk].fx = 0.0;
		dem[kk].fy = 0.0;
		dem[kk].mo = 0.0;
		
	}
	
}
