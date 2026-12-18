/* 2D/3D seismic modelling, RTM and FWI code
 *-----------------------------------------------------------------------
 *  Copyright (c) Pengliang Yang, 2026, Laoshan Laboratory, China
 *  Copyright (c) Pengliang Yang, 2020, Harbin Institute of Technology, China
 *  Copyright (c) Pengliang Yang, 2018, University Grenoble Alpes, France
 *  Homepage: https://yangpl.wordpress.com
 *  E-mail: ypl.2100@gmail.com
 *--------------------------------------------------------------------------*/
#include "cstd.h"
#include "sim.h"

static void cpml_init_axis(float **pa, float **pb, float **pa_ph, float **pb_ph,
			   int nb, float d, float vmax, float freq, float dt)
/*< initialize CPML damping coefficients for one axis with grid spacing d >*/
{
  int ib;
  float x, lx, damp, damp0;
  float Rc = 1e-5;
  float alpha = PI*freq;

  *pa = alloc1float(nb);
  *pb = alloc1float(nb);
  *pa_ph = alloc1float(nb);
  *pb_ph = alloc1float(nb);

  lx = nb*d;
  damp0 = -3.*vmax*logf(Rc)/(2.*lx);
  for(ib=0; ib<nb; ib++)   {
    /* Pressure and velocity live on staggered nodes, so CPML coefficients are
     * tabulated at integer and half-grid nodes. */
    x = (nb-ib)*d;//should not allow x=0
    x /= lx;
    damp = damp0*x*x;
    (*pb)[ib] = exp(-(damp+alpha)*dt);
    (*pa)[ib] = damp*((*pb)[ib] - 1.0)/(damp + alpha);

    x = (nb-ib-0.5)*d;//should not allow x=0, half grid shifted
    x /= lx;
    damp = damp0*x*x;
    (*pb_ph)[ib] = exp(-(damp+alpha)*dt);
    (*pa_ph)[ib] = damp*((*pb_ph)[ib] - 1.0)/(damp + alpha);
  }
}

void cpml_init(sim_t *sim)
/*< initialize PML absorbing coefficients, one profile per axis >*/
{
  float d3;

  d3 = (sim->d3>0)? sim->d3 : 1.;
  cpml_init_axis(&sim->pmla1, &sim->pmlb1, &sim->pmla1_ph, &sim->pmlb1_ph,
		 sim->nb, sim->d1, sim->vmax, sim->freq, sim->dt);
  cpml_init_axis(&sim->pmla2, &sim->pmlb2, &sim->pmla2_ph, &sim->pmlb2_ph,
		 sim->nb, sim->d2, sim->vmax, sim->freq, sim->dt);
  cpml_init_axis(&sim->pmla3, &sim->pmlb3, &sim->pmla3_ph, &sim->pmlb3_ph,
		 sim->nb, d3, sim->vmax, sim->freq, sim->dt);
}

void cpml_free(sim_t *sim)
{
  free1float(sim->pmla1);
  free1float(sim->pmlb1);
  free1float(sim->pmla2);
  free1float(sim->pmlb2);
  free1float(sim->pmla3);
  free1float(sim->pmlb3);
  free1float(sim->pmla1_ph);
  free1float(sim->pmlb1_ph);
  free1float(sim->pmla2_ph);
  free1float(sim->pmlb2_ph);
  free1float(sim->pmla3_ph);
  free1float(sim->pmlb3_ph);
}
