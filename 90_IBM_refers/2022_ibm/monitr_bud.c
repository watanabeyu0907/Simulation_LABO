extern double calc_bud1(coord **, coord **);
extern double calc_bud2(coord **);
extern double calc_bud3(coord **);
extern double calc_bud4(coord **, coord **, coord **, coord **);
		   
void monitr_bud(int tt, double **data,
				coord  **uu2, coord  **uu3,
				coord  **vx2, coord  **vx3)
{
	
	data[tt][2] = calc_bud1(uu2, uu3);
	data[tt][3] =+calc_bud2(uu2)
				 +calc_bud2(uu3);
	data[tt][4] =+calc_bud3(uu2)
				 +calc_bud3(uu3);
	data[tt][5] = calc_bud4(uu2, uu3, vx2, vx3);
	
}

