"""C4 Union3 spectral, lensing, BAO and SN likelihood, independently evaluated."""
from io import BytesIO
from zipfile import ZipFile

import camb
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

from audit_io import load, pinned, save

CENTER = np.array([.0224,.1195,1.041,.055,3.045,.968,1.10,1.0])
SCALE = np.array([.0002,.002,.0004,.009,.016,.006,.05,.0025])
LOWER = np.array([.019,.09,1.030,.02,2.8,.90,.6,.98])
UPPER = np.array([.026,.15,1.050,.11,3.3,1.03,1.8,1.02])


def archive_table(archive, tail):
    names = [i for i in archive.namelist() if i.endswith("/"+tail) or i==tail]
    if len(names) != 1:
        raise ValueError((tail,names))
    return np.loadtxt(BytesIO(archive.read(names[0])))


def gauss_residual(cov, data):
    chol = np.linalg.cholesky(cov)
    return lambda model: solve_triangular(chol, model-data, lower=True, check_finite=False)


def plik_data():
    with ZipFile(pinned("plik_lite_cobaya")) as z:
        a = archive_table(z, "blmin.dat").astype(int)
        b = archive_table(z, "blmax.dat").astype(int)
        w = archive_table(z, "bweight.dat")
        d = archive_table(z, "cl_cmb_plik_v22.dat")[:,1]
        raw = np.frombuffer(z.read("c_matrix_plik_v22.dat"), dtype="<f8", offset=4,
                            count=len(d)**2).reshape(len(d),-1)
    cov = np.tril(raw) + np.tril(raw,-1).T
    planck_response = []
    for count in (215,199):
        mat = np.zeros((count,2509))
        for i,(start, stop) in enumerate(zip(a[:count], b[:count])):
            mat[i,start+30:stop+31] = w[start:stop+1]
        planck_response.append(mat)
    return planck_response, gauss_residual(cov,d)


def low_t_data():
    with ZipFile(pinned("plik_lite_prince")) as z:
        root = "data/planck2018_low_ell/"
        a = archive_table(z,root+"blmin_low_ell.dat").astype(int)
        b = archive_table(z,root+"blmax_low_ell.dat").astype(int)
        w = archive_table(z,root+"bweight_low_ell.dat")
        data = archive_table(z,root+"CTT_bin_low_ell_2018.dat")
    return a,b,w,data


def lens_data():
    with ZipFile(pinned("pr4_lensing_src")) as z:
        stem = "pp_consext8_npipe_smicaed_TiPi_jTP_pre30T_kfilt_rdn0cov_PS1"
        d = archive_table(z,stem+"_bandpowers.dat")[:,4]
        fid = archive_table(z,stem+"_lensing_fiducial_correction.dat")[:,1]
        cov = archive_table(z,stem+"_cov.dat")
        mats = np.zeros((len(d),4,2501))
        for i in range(len(d)):
            name = f"window{i+1}.dat"
            w = archive_table(z,stem+"_window/"+name)
            t = archive_table(z,stem+"_lens_delta_window/"+name)
            good = (t[:,0]>=2)&(t[:,0]<=2500)
            mats[i][:,t[good,0].astype(int)] = t[good,1:].T
            mats[i,3,w[:,0].astype(int)] += w[:,1]
    return mats, fid, gauss_residual(cov,d)


class C4:
    def __init__(self):
        self.band_window, self.plik = plik_data()
        self.low_t = low_t_data()
        with ZipFile(pinned("simall_lowE")) as z:
            self.simall = archive_table(z,"prob_table.txt")
        self.lens_window, self.lens_fid, self.lens = lens_data()
        raw = [ln.split() for ln in pinned("desi_dr2_mean").read_text().splitlines()
               if ln.strip() and not ln.startswith("#")]
        self.bao_z = np.asarray([float(r[0]) for r in raw])
        self.bao_kind = [r[2] for r in raw]
        self.bao = gauss_residual(np.loadtxt(pinned("desi_dr2_cov")),np.array([float(r[1]) for r in raw]))
        with ZipFile(pinned("sn_data_union3")) as z:
            name = next(n for n in z.namelist() if n.endswith("/Union3/lcparam_full.txt"))
            lines = z.read(name).decode().splitlines()
            labels = lines[0].lstrip("#").split()
            idx = [labels.index(n) for n in ("zcmb","mb")]
            self.sn_z, sn_d = np.loadtxt(lines[1:],usecols=idx).T
            s = archive_table(z,"Union3/mag_covmat.txt")
        self.sn = gauss_residual(s[1:].reshape(int(s[0]),-1), sn_d)
        chol = np.linalg.cholesky(s[1:].reshape(int(s[0]),-1))
        unit = solve_triangular(chol,np.ones_like(sn_d),lower=True)
        self.sn_u = unit/np.linalg.norm(unit)
        self.last_key = None

    def theory(self, x, de):
        # A_planck is fast. Hold CAMB results fixed when only that parameter changes.
        key = tuple(x[:7]) + tuple(de)
        if key == self.last_key:
            return self.last_value
        ob,oc,theta,tau,log_a,ns,al = x[:7]
        p = camb.CAMBparams()
        p.set_dark_energy(w=de[0],wa=de[1],dark_energy_model="ppf")
        p.set_cosmology(ombh2=ob,omch2=oc,cosmomc_theta=theta*.01,tau=tau,mnu=.06,nnu=3.044,
                        theta_H0_range=[30,120])
        p.InitPower.set_params(As=np.exp(log_a)*1.e-10,ns=ns)
        p.set_for_lmax(3050,lens_potential_accuracy=1)
        p.Alens=al
        res = camb.get_results(p)
        dl = res.get_total_cls(3000,CMB_unit="muK")
        lens = res.get_lens_potential_cls(3000,CMB_unit="muK")[:,0] / al
        dm = res.comoving_radial_distance(self.bao_z)
        dh = 299792.458 / res.hubble_parameter(self.bao_z)
        dv = np.cbrt(self.bao_z * dm**2 * dh)
        rd = res.get_derived_params()["rdrag"]
        dist = {"DM_over_rs":dm/rd,"DH_over_rs":dh/rd,"DV_over_rs":dv/rd}
        rb = self.bao(np.array([dist[k][i] for i,k in enumerate(self.bao_kind)]))
        rs = self.sn(5*np.log10((1+self.sn_z)*res.comoving_radial_distance(self.sn_z)))
        rs -= (rs @ self.sn_u)*self.sn_u
        self.last_key = key
        self.last_value = dl,lens,rb,rs
        return self.last_value

    def blocks(self,x,de):
        dl,lens,bao,sn = self.theory(x,de)
        cal = x[7]
        corrected = dl / cal**2
        ell = np.arange(2,2509)
        cl = np.zeros((2509,4))
        cl[2:] = 2*np.pi*corrected[2:2509]/(ell*(ell+1))[:,None]
        tt,pol = self.band_window
        bands = np.concatenate([tt @ cl[:,0], pol @ cl[:,3], pol @ cl[:,1]])
        a,b,w,data = self.low_t
        low_t = (np.array([w[i:j+1] @ cl[i+2:j+3,0] for i,j in zip(a,b)]) - data[:,1])/data[:,2]
        d_ee = corrected[2:30,1]
        axis = np.arange(len(self.simall))*1.e-4
        ee = []
        for i,d in enumerate(d_ee):
            likelihood = self.simall[:,i]
            best = likelihood.argmax()
            likelihood_ratio = max(0, 2*(likelihood[best] - np.interp(d,axis,likelihood)))
            ee.append(np.sign(d-axis[best])*np.sqrt(likelihood_ratio))
        in_lens = np.stack([spectrum[:2501] for spectrum in (corrected[:,0],corrected[:,1],corrected[:,3],lens)])
        lens_model = np.einsum("ijk,jk->i",self.lens_window,in_lens)-self.lens_fid
        return {"plik":self.plik(bands),"lowTT":low_t,"lowEE":np.asarray(ee),
                "pr4lens_b":self.lens(lens_model),"BAO":bao,"SN":sn,"priors":np.array([(cal-1)/.0025])}

    def residual(self,x,de):
        return np.concatenate(list(self.blocks(x,de).values()))


def fit(like, model, initial=None, fixed=None, data_shift=None, max_nfev=35):
    lower, upper = (LOWER-CENTER)/SCALE, (UPPER-CENTER)/SCALE
    initial_base = np.zeros(8) if initial is None else (np.asarray(initial[:8])-CENTER)/SCALE
    if model=="CPL":
        de_scale = np.array([.1,.3])
        de_center = np.array([-.8,-.6])
        de_start = de_center if initial is None else np.array(initial[8:])
        l, h = (np.array([-1.30,-1.95])-de_center)/de_scale,(np.array([-.55,.75])-de_center)/de_scale
        unpack = lambda a: tuple(a[8:]*de_scale+de_center)
    elif model=="nonphantom":
        de_scale = np.array([.1,.3])
        de_center = np.zeros(2)
        de_start = np.array([.08,.015]) if initial is None else np.array(initial[8:])
        l, h = np.zeros(2),np.array([.45,.98])/de_scale
        unpack = lambda a: (-1 + a[8]*de_scale[0], a[9]*de_scale[1]-a[8]*de_scale[0])
    else:
        de_scale = de_center = de_start = l = h = np.empty(0)
        unpack = lambda _: fixed if fixed is not None else (-1.,0.)
    lo, hi = np.r_[lower,l],np.r_[upper,h]
    x0 = np.clip(np.r_[initial_base,(de_start-de_center)/de_scale],lo+1.e-8,hi-1.e-8)
    def residual(a):
        de = unpack(a)
        if sum(de) > -.02:
            # Avoid invalid PPF extrapolation in distant trial steps.
            return np.full(1+613+2+28+len(like.lens_fid)+len(like.bao_z)+len(like.sn_z),1e3)
        r = like.residual(CENTER+a[:8]*SCALE,de)
        return r if data_shift is None else r-data_shift
    # Explicit finite differences in scaled coordinates avoid CAMB numerical noise at machine steps.
    def jac(a):
        f0 = residual(a)
        rows = []
        for i in range(len(a)):
            delta = .045 if i<8 else .035
            up, down = a.copy(),a.copy()
            up[i], down[i] = min(hi[i],a[i]+delta), max(lo[i],a[i]-delta)
            top = residual(up) if up[i] != a[i] else f0
            bot = residual(down) if down[i] != a[i] else f0
            rows.append((top-bot)/(up[i]-down[i]))
        return np.column_stack(rows)
    result = least_squares(residual,x0,jac=jac,bounds=(lo,hi),ftol=1e-8,xtol=5.e-7,gtol=1e-7,max_nfev=max_nfev)
    x = CENTER+result.x[:8]*SCALE
    de = unpack(result.x)
    return {"chi2": float(result.fun @ result.fun), "A_L": float(x[6]), "x": x.tolist(), "w0_wa":list(de),
            "solver_status":int(result.status),"function_evaluations":int(result.nfev),
            "bounded_optimality":float(result.optimality),
            "component_chi2":{k:float(v@v) for k,v in like.blocks(x,de).items()}}


def main():
    like = C4()
    track = load("cosmo_fit_results.json")["C4|Union3|AL_free=True"]
    out = {"fits":{},"at_published_parameters":{},"CAMB":camb.__version__}
    for model in ("LCDM","CPL","nonphantom"):
        ref = track[model]
        x, de = ref["x"][:8],ref["w0_wa"] or [-1.,0.]
        residual = like.residual(x,de)
        out["at_published_parameters"][model] = float(residual @ residual)
        out["fits"][model] = fit(like, model)
        print(model, out["fits"][model],flush=True)
        save("c4_fit_audit.json",out)
    out["Q"] = out["fits"]["nonphantom"]["chi2"]-out["fits"]["CPL"]["chi2"]
    save("c4_fit_audit.json",out)


if __name__=="__main__":
    main()
