from ..config import *
from .operations import *

def approx_vf(cond, n=7, overwrite_vf=False, verbose=True, method='uniform', avg_method='simpson') -> float:
    """
    Approximate liquid velocity using a 1/n power-law profile.

    method='uniform':
        Original formulation using area-averaged void fraction.

    method='nonuniform':
        Normalize using the measured local void-fraction distribution,
        enforcing <(1-alpha) * vf_approx> = jf.

    Returns
    -------
    Area-averaged 'vf_approx'.

    Stores
    ------
    'vf_approx' : Approximated local liquid velocity.
    'vf_weight' : Liquid-fraction-weighted profile (nonuniform method only).
    """

    if n <= 0:
        raise ValueError("n must be positive.")

    if method not in ('uniform', 'nonuniform'):
        raise ValueError("method must be 'uniform' or 'nonuniform'.")

    cond.mirror()

    if method == 'uniform':
        alpha_avg = area_avg(cond, 'alpha', method=avg_method)
        denominator = (1 - alpha_avg) * (2*n**2) / ((n+1)*(2*n+1))

    elif method == 'nonuniform':
        for angle, r_dict in cond.data.items():
            for rstar, midas_dict in r_dict.items():
                profile = (1 - abs(rstar))**(1/n)
                midas_dict['vf_weight'] = (1 - midas_dict['alpha']) * profile

        denominator = area_avg(cond, 'vf_weight', method=avg_method)

    if not np.isfinite(denominator) or denominator <= 0:
        raise ValueError("Invalid normalization denominator in approx_vf().")

    vf_max = cond.jf / denominator

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            vf_approx = vf_max * (1 - abs(rstar))**(1/n)

            if overwrite_vf and 'vf' in midas_dict:
                if verbose:
                    print("Warning: Overwriting vf with approximated vf")
                    verbose = False

                midas_dict.update({'vf': vf_approx})
            
            midas_dict.update({'vf_approx': vf_approx})

    return area_avg(cond, 'vf_approx', method=avg_method)

def approx_vg(cond, method = 'vr', n = 7, update_ug1 = False) -> None:
    """Method for approximating :math:`v_{g}` with power-law relation. I don't think this makes sense
    
    **Args**:
    
        - ``method``: method to use for approximating :math:`v_{g}`. Defaults to 'vr'.
            - ``'power-law'``, pretty stupid for bubbly flows, not recommended

            .. math:: v_{g, approx} = \\frac{(n+1)(2n+1)}{ (2n^{2})}  (j_{g} / \\langle \\alpha \\rangle)  (1 - |r^{*}|)^{1/n}

            - ``'vrmodel'``

            .. math:: v_{g, approx} = v_{f} + v_{r, model}

            - ``'vr'``

            .. math:: v_{g, approx} = v_{f} + v_{r}

        - ``n``: power. Defaults to 7.
        - ``update_ug1``: overwrite ``ug1`` in ``midas_dict``. Defaults to False.
    
    **Raises**:
    
        - ``ValueError``: If unknown method selected
    
    **Returns**:
    
        - Area-averaged ``'vg_approx'``
        - Stores:
            - ``'vg_approx'`` in ``midas_dict``
            - ``'ug1'``, if it does not alread exist in midas_dict
    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            if method == 'power-law':
                vg_approx = (n+1)*(2*n+1) / (2*n*n) * (cond.jgloc / (area_avg(cond,'alpha'))) * (1 - abs(rstar))**(1/n)
            elif method == 'vrmodel':
                if 'vr_model' not in midas_dict.keys():
                    cond.calc_vr_model()
                vg_approx = midas_dict['vf_approx'] + midas_dict['vr_model']
            elif method == 'vr':
                vg_approx = midas_dict['vf'] + midas_dict['vr']
            elif type(method) is float:
                vg_approx = method
            else:
                raise ValueError(f"Unknown method for approximating vg: {method}")
            
            if update_ug1 and 'ug1' not in midas_dict.keys():
                midas_dict.update({'ug1': vg_approx})
            
            midas_dict.update({'vg_approx': vg_approx})

    return area_avg(cond,'vg_approx')

def calc_vf_naive(cond):
    """Calculate :math:`v_{f}`, :math:`j_{f}`, :math:`v_{r}` based on single-phase Pitot-tube equation

    .. math:: v_{f, naive} = \\sqrt{ \\frac{2 \\Delta p}{\\rho_{f}} }        
    
    **Raises**:
    
        - ``NotImplementedError``: If ``'delta_p'`` not in ``midas_dict``
    
    **Returns**:
    
        - Area-average ``'vf_naive'``
        - Stores:
            - ``'vf_naive'`` in ``'midas_dict'``
            - ``'jf_naive'`` in ``'midas_dict'``
            - ``'vr_naive'`` in ``'midas_dict'``
    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                vf_naive = midas_dict['vf_naive']
            except KeyError:
                try:
                    dp = midas_dict['delta_p'] * 6894.757
                except:
                    raise NotImplementedError("Δp needed for cacluclation of vf_naive")
                
                vf_naive = np.sqrt( 2*dp / cond.rho_f)
            
            midas_dict.update({'vf_naive': vf_naive})
            midas_dict.update({'jf_naive': (1-midas_dict['alpha'])* vf_naive})
            
            vg = midas_dict['ug1']
            if vg == 0:
                vr_naive = 0
            else:
                vr_naive = vg - vf_naive
            midas_dict.update({'vr_naive':  vr_naive})

    return area_avg(cond,'vf_naive')

def calc_vf(cond, method = 'dix', newparam = 'vf_recalc'):
    """Calculate :math:`v_{f}` based on Pitot-tube equation given by Riemann et al., modified by Dix (Equation 3.1 in 2025 thesis).
    Function authored by David Kang.
    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                vf_recalc = midas_dict[newparam]
            except KeyError:
                try:
                    dp = midas_dict['delta_p'] * 6894.757
                except:
                    raise NotImplementedError("Δp needed for calculation of vf_naive")
                
                vf_recalc = np.sqrt( 2*dp / ((1-midas_dict['alpha'])*cond.rho_f) )
            
            midas_dict.update({newparam: vf_recalc})

    return area_avg(cond,newparam)

def calc_vr(cond, method = None, quiet = False) -> None:
    """Calculate relative velocity

    .. math:: v_{r} = v_{g,1} - v_{f}

    Note that if vg = 0, then this method says vr = 0. This will happen when no data is present, such as in the bottom of the pipe in horizontal, when this is not necessarily true.
    
    **Args**:
    
        - ``method``: method to calculate :math:`v_r`. Defaults to None.

            - ``'approx'``, uses ``'vf_approx'`` in ``midas_dict``
            - ``'None'``, uses ``'vf'`` in ``midas_dict``

        - ``quiet``: warn if approximating. Defaults to False.
    
    **Returns**:
    
        - Area-average vr
        - Stores ``'vr'`` in ``midas_dict``
    """

    cond.mirror()

    if method == 'approx' or cond.check_param('vf') != True:
        approx_vf(cond)

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                if method == None:
                    vf = midas_dict['vf']
                elif method == 'approx':
                    vf = midas_dict['vf_approx']

            except:
                if not quiet:
                    print("Warning: Approximating vf in calculating vr, since no data found")
                    warn_approx = False
                vf = midas_dict['vf']

            vg = midas_dict['ug1']

            if vg == 0: # should be the same as α = 0, could maybe switch this to that
                vr = 0 # this is an assumption, similar to void weighting
                
            else:
                vr = vg - vf

            try:
                if abs( midas_dict['vr'] - vr ) < 0.00001:
                    pass
                elif not quiet:
                    print(f"Warning: vr already present for {rstar}, {angle}°, but doesn't match subtraction. Will update and overwrite")
                    midas_dict.update({'vr': vr})
                elif quiet:    
                    midas_dict.update({'vr': vr})
            except:
                midas_dict.update({'vr': vr})
                
    return area_avg(cond,'vr')

def calc_vr2(cond, warn_approx = True) -> None:
    """Method for calculating relative velocity based on ``'ug2'``

    .. math:: v_{r,2} = v_{g, 2} - v_{f}
    
    Note that if vg2 = 0, then this method says vr2 = 0. This will happen when no data is present,
    such as in the bottom of the pipe in horizontal, when this is not necessarily true

    **Args**:
    
        - ``warn_approx``: flag for warning if :math`v_r` is not found and function is approximating. Defaults to True.
    
    **Returns**:
    
        - Area-average vr2
        - Stores ``'vr2'`` in ``midas_dict``
    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                vf = midas_dict['vf']
            except:
                if warn_approx:
                    print("Warning: Approximating vf in calculating vr, since no data found")
                    warn_approx = False
                approx_vf(cond)
                vf = midas_dict['vf']
            vg = midas_dict['ug2']

            if vg == 0: # should be the same as α = 0, could maybe switch this to that
                vr = 0 # this is an assumption, similar to void weighting
                
            else:
                vr = vg - vf

            try:
                if abs( midas_dict['vr2'] - vr ) < 0.00001:
                    pass
                else:
                    print(f"Warning: vr2 already present for {rstar}, {angle}°, but doesn't match subtraction. Will update and overwrite")
                    midas_dict.update({'vr2': vr})
            except:
                midas_dict.update({'vr2': vr})
                

    return area_avg(cond,'vr2')

def calc_vrj(cond, method = None, quiet = False) -> None:
    """Experimenting with one-dimensionalization of relative velocity. Calculate the void-weighted area-average of the difference in local superficial velocities.

    .. math:: v_{rj} = j_{g} - j_{f}
    
    **Returns**:
    
        - Void-weighted area-averaged vrj
        - Stores ``'vrj'`` in ``midas_dict``
    """

    cond.mirror()

    if method == 'approx' or cond.check_param('vf') != True:
        approx_vf(cond)

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                # Still need vf to calculate local superficial velocity
                if method == None:
                    vf = midas_dict['vf']
                elif method == 'approx':
                    vf = midas_dict['vf_approx']

            except:
                if not quiet:
                    print("Warning: Approximating vf in calculating vr, since no data found")
                    warn_approx = False
                vf = midas_dict['vf']

            vg = midas_dict['ug1']
            alpha = midas_dict['alpha']

            vrj = (alpha * vg) - ((1 - alpha) * vf)

            midas_dict.update({'vrj': vrj})
                
    return void_area_avg(cond,'vrj')

def calc_vgj(cond, method = None, verbose = True) -> None:
    """Method for calculating :math:`V_{gj}`. Authored by Adam Dix, modified by David Kang 11SEP25.
    
    **Args**:
    
        - ``warn_approx``: flag for warning if :math:`V_{gj}` is not found and function is approximating. Defaults to True.
    
    **Returns**:
    
        - Void-weighted area-averaged Vgj
        - Stores:
            - ``'vgj'`` in ``midas_dict``
            - ``'j'`` in ``midas_dict``
            - ``'alpha_j'`` in ``midas_dict``
    """

    cond.mirror()

    if method == 'approx' or cond.check_param('vf') != True:
        approx_vf(cond)

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            
            if method == 'approx':
                j_local = midas_dict['alpha'] * midas_dict['ug1'] + (1 - midas_dict['alpha']) * midas_dict['vf_approx']

            else:
                if cond.check_param('vf') == True:
                    j_local = midas_dict['alpha'] * midas_dict['ug1'] + (1 - midas_dict['alpha']) * midas_dict['vf']
                else:
                    if verbose:
                        print("Warning: Approximating vf in calculating local j, since no data found")
                        verbose = False

                    j_local = midas_dict['alpha'] * midas_dict['ug1'] + (1 - midas_dict['alpha']) * midas_dict['vf_approx']

            vgj = midas_dict['ug1'] - j_local
            alpha_j = midas_dict['alpha'] * j_local
            vr_back = vgj / (1 - midas_dict['alpha'])

            midas_dict.update({'vgj': vgj})
            midas_dict.update({'j': j_local})
            midas_dict.update({'alpha_j': alpha_j})
            midas_dict.update({'vr_back': vr_back})

    return void_area_avg(cond,'vgj')

def calc_vr_uncertainty(cond, sigma_vg=0.1, sigma_alpha=0.05, sigma_dp=0.03, percentage = True):
    """Function to calculate the uncertainty in pitot-tube measurements
    
    **Args:**

        - ``sigma_vg``: _description_. Defaults to 0.1.
        - ``sigma_alpha``: _description_. Defaults to 0.05.
        - ``sigma_dp``: _description_. Defaults to 0.03.
        - ``percentage``: are the preceeding . Defaults to True.
    
    Returns:
        - _description_
    """

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            alpha = midas_dict['alpha']
            dp = midas_dict['delta_p']

            if percentage:
                midas_dict['sigma_vg'] = sigma_vg * midas_dict['ug1']
            else:
                midas_dict['sigma_vg'] = sigma_vg

            if percentage:
                midas_dict['sigma_dp'] = sigma_dp * midas_dict['delta_p']
            else:
                midas_dict['sigma_dp'] = sigma_dp

            if percentage:
                midas_dict['sigma_alpha'] = sigma_alpha * midas_dict['alpha']
            else:
                midas_dict['sigma_alpha'] = sigma_alpha
            
            if dp == 0:
                midas_dict['sigma_vf'] = 0
                midas_dict['sigma_vr'] = 0
            else:
                midas_dict['sigma_vf'] = np.sqrt( 1./(2*cond.rho_f) * (sigma_dp**2/((1-alpha)*dp)  + sigma_alpha**2 * dp / (1-alpha)**3) )
                midas_dict['sigma_vr'] = np.sqrt( midas_dict['sigma_vf']**2 + midas_dict['sigma_vg']**2)

    return area_avg(cond,'sigma_vr')

def calc_vwvg(cond) -> None:
    """Calculates :math:`\\langle \\langle V_{gj} \\rangle \\rangle` via a rough method
    
    .. math:: \\langle \\langle V_{gj} \\rangle \\rangle = \\frac{j_{g, loc} }{\\langle \\alpha \\rangle}
    
    **Returns**:
    
        - :math:`V_{gj}`
        - Stores ``cond.vwvg``
    """

    print("This guy needs work, probably don't want to use it")
    cond.vwvg = cond.jgloc / area_avg(cond,'alpha')
    return cond.jgloc / area_avg(cond,'alpha')

def calc_W(cond):
    """Calculates W
    
    .. math:: W = \\frac{v_r}{v_f}
    
    **Returns**:
    
        - Area-average W
        - Stores ``'W'`` in ``midas_dict``
    """

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():
            try:
                vfp = midas_dict['vf']
            except KeyError:
                calc_vr(cond)

            if vfp == 0:
                if midas_dict['vr'] != 0:
                    print("Warning, vf = 0 but vr != 0. Defaulting to W = 0")
                midas_dict.update({
                        'W' : 0
                    })
            else:

                midas_dict.update({
                    'W' : midas_dict['vr'] / vfp
                })

    return area_avg(cond,'W')

def calc_diff(cond, param1, param2, newparam = 'diff', suppress_zero = True):
    """Calculate difference between two parameters. Authored by David Kang 11SEP25 to simplify calc_vr() usage.
    Specifically, I'm not a fan of how vr refers to both vr calculated by measured vf and vr estimated by an approximated vf.

    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():

            if suppress_zero == True and midas_dict['alpha'] == 0:
                diff = 0
            else:
                diff = midas_dict[param1] - midas_dict[param2]

            midas_dict[newparam] = diff

    return area_avg(cond,newparam)

def calc_quot(cond, param1, param2, newparam = 'quot', suppress_zero = True):
    """Calculate quotient between two parameters. Authored by David Kang 26SEP25 to flexibly implement back-calculation of vr from Vgj.
    
    """

    cond.mirror()

    for angle, r_dict in cond.data.items():
        for rstar, midas_dict in r_dict.items():

            if suppress_zero == True and midas_dict['alpha'] == 0:
                quot = 0
            else:
                quot = midas_dict[param1] / midas_dict[param2]

            midas_dict[newparam] = quot

    return area_avg(cond,newparam)