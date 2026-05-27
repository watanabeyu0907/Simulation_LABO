void memmove_coord(coord **u1, coord **u2)
{
	int jj;
	int para_ny_4 = para.ny+4;
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	shared(para, para_ny_4, u1, u2)
	#endif
	for(jj=0; jj<para_ny_4; jj++){
		memmove(u1[jj], u2[jj], (para.nx+4)*sizeof(coord));
	}
	
}