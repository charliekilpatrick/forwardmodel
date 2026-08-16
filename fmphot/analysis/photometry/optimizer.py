"""Nelder-Mead and Levenberg-Marquardt minimizers used by photometry.

DavidsNM-style wrappers: ``miniNM_new`` / ``miniLM_new`` plus
Jacobian, covariance, and FITS helpers.
"""
import fmphot.common.threads as _fmphot_threads
_fmphot_threads.pin_thread_env()
from numpy import *
from builtins import max, min
import copy
from astropy.io import fits
import time
from scipy.sparse import lil_matrix

# Version 1: Starting to keep track of versions
# 1.01: added wmat_to_rho
# 1.02: Prints out diagnostics for incorrectly-sized Wmat in LM
# 1.03: Added 'verbose' option to secderiv
# 1.04: Added wmat_to_errormat
# 1.05: Added option to save jacobian from LM as something
# 1.06: Added wrapper around miniLM, including cov mat return
# 1.07: Added wrapper around miniNM
# 1.08: Added option to turn Cmat computation off for miniNM_new
# 1.10: Jacobian now stored as sparse matrix.
# 1.11: 'verbose' option for secderiv passed through miniNM_new
# 1.12: Added 'save_patches'
# 1.13: Added nan check to miniLM
# 1.14: Added option to miniLM to use dense jacobian matrices (faster, if they are dense)
# 1.15: Added option to miniLM_new to not return Cmat, won't recompute Jacobian after search!
# 1.16: Added option to miniLM to use multiprocessing pool
# 1.17: Added eigenvector decomposition (better linalg.eig)
# 1.18: Added save_jacobian to miniLM
# 1.19: pool works now in miniLM
# 1.20: Warns about determinant
# 1.21: Secder automatic sign flip if it sees the fit is up against a bound
# 1.22: Improved version of save_patches
# 1.23: Frame-parallel SN Jacobian; reuse accumulated JtJ

def eig(the_matrix):
    """Eigen-decompose a matrix, sorted by descending eigenvalue.

    Parameters
    ----------
    the_matrix : ndarray
        Square matrix to decompose.

    Returns
    -------
    evals : ndarray or int
        Eigenvalues, or 0 if the matrix contains NaNs.
    evecs : ndarray or int
        Corresponding eigenvectors as rows, or 0 on failure.
    evecs_norm : ndarray or int
        Eigenvectors scaled by ``sqrt(evals)``, or 0 on failure.
    """
    if any(isnan(the_matrix)):
        print("Couldn't decompose matrix!")
        return 0, 0, 0

    evals, evecs = linalg.eig(the_matrix)

    inds = argsort(evals)[::-1]

    evecs = transpose(evecs)
    evecs = evecs[inds]
    evals = evals[inds]
    evecs_norm = array([evecs[i]*sqrt(evals[i]) for i in range(len(evecs))])
    return evals, evecs, evecs_norm


def save_img(dat, imname):
    """Write an array to a single-HDU FITS file.

    Parameters
    ----------
    dat : array-like
        Image or cube written as the primary HDU.
    imname : str
        Destination FITS path (overwritten if it exists).
    """

    fitsobj = fits.HDUList()
    hdu = fits.PrimaryHDU()
    hdu.data = dat
    fitsobj.append(hdu)
    fitsobj.writeto(imname, overwrite=True)
    fitsobj.close()



def save_patches(patch_list, imname):
    """Tile 2-D patches into one FITS mosaic.

    Parameters
    ----------
    patch_list : sequence of array-like
        Patches of equal shape. An empty or invalid list writes
        a 0x0 image and returns 0.
    imname : str
        Destination FITS path.

    Returns
    -------
    status : int or None
        0 if there were no patches; otherwise None after write.
    """
    try:
        patch1 = len(patch_list[0])
        patch2 = len(patch_list[0][0])
    except:
        save_img(zeros([0,0]), imname)
        return 0

    ideal_pix_on_a_side = sqrt(len(patch_list)*patch1*patch2*1.)
    grid1 = int(ceil(ideal_pix_on_a_side/patch1))
    grid2 = int(ceil(ideal_pix_on_a_side/patch2))

    all_data = zeros([grid1*patch1, grid2*patch2], dtype=float64) + sqrt(-1.)

    max_i = 0
    max_j = 0
    for i in range(len(patch_list)):
        ipos = i % grid1
        jpos = int(floor(i / grid1))

        all_data[ipos*patch1 : (ipos + 1)*patch1,
                 jpos*patch2 : (jpos + 1)*patch2] = patch_list[i]

        max_i = max(max_i, (ipos + 1)*patch1)
        max_j = max(max_j, (jpos + 1)*patch2)

    save_img(all_data[:max_i, :max_j], imname)


def get_simpons_weights(n):
    """Normalized Simpson quadrature weights for an odd-length grid.

    Parameters
    ----------
    n : int
        Number of samples; must be odd.

    Returns
    -------
    weights : ndarray or None
        Weights summing to 1, or None if ``n`` is even.
    """
    if n%2 != 1:
        print("n should be odd!", n)
        return None
    weights = zeros(n, dtype=float64)
    weights[1::2] = 4.
    weights[0::2] = 2.
    weights[0] = 1.
    weights[n - 1] = 1.

    return weights/sum(weights)


# Start of minimization routines

def wmat_to_rhomat(wmat):
    """Convert a weight matrix to a correlation matrix.

    Parameters
    ----------
    wmat : ndarray
        Symmetric weight (inverse-covariance) matrix.

    Returns
    -------
    rhomat : ndarray
        Correlation matrix of the inverted covariance.
    """
    covmat = linalg.inv(wmat)
    rhomat = zeros(wmat.shape, dtype=float64)


    for i in range(len(wmat)):
        for j in range(len(wmat)):
            rhomat[i,j] = covmat[i,j]/sqrt(covmat[i,i]*covmat[j,j])
    return rhomat

def wmat_to_errormat(wmat):
    """Convert a weight matrix to a signed-sqrt covariance.

    Parameters
    ----------
    wmat : ndarray
        Symmetric weight (inverse-covariance) matrix.

    Returns
    -------
    errormat : ndarray
        ``sign(C_ij) * sqrt(|C_ij|)`` of the inverted covariance.
    """
    covmat = linalg.inv(wmat)
    errormat = zeros(wmat.shape, dtype=float64)


    for i in range(len(wmat)):
        for j in range(len(wmat)):
            errormat[i,j] = sign(covmat[i,j])*sqrt(abs(covmat[i,j]))
    return errormat

def smoothprior(x): # quadratic for small x, linear for large
    """Smooth penalty that is quadratic near 0 and linear at large |x|.

    Parameters
    ----------
    x : float or ndarray
        Residual from the target chi-squared.

    Returns
    -------
    penalty : float or ndarray
        ``1000 * (sqrt(1 + x^2) - 1)``.
    """
    return 1000.*(sqrt(1. + x**2.) - 1.)



def f(P, merged_list):
    """Evaluate the chi-squared function stored in ``merged_list``.

    Parameters
    ----------
    P : array-like
        Parameter vector.
    merged_list : list
        ``[chi2fn, inlimit, ...]``; extra items are passed to
        ``chi2fn``.

    Returns
    -------
    chi2 : float
        Value of ``chi2fn(P, merged_list[2:])``.
    """
    chi2fn = merged_list[0]
    return chi2fn(P, merged_list[2:])


def listsort(pf):
    """Sort a simplex by ascending function value.

    Parameters
    ----------
    pf : list
        ``[P, F]`` vertices and their chi-squared values.

    Returns
    -------
    pf : list
        ``[P, F]`` reordered so ``F[0]`` is the minimum.
    """
    [P, F] = pf

    tmplist = []
    for i in range(len(P)):
        tmplist.append([F[i], P[i].tolist()])
    tmplist.sort()

    P = []
    F = []
    for i in range(len(tmplist)):
        P.append(tmplist[i][1])
        F.append(tmplist[i][0])
    P = array(P, dtype=float64)
    return [P, F]

def strlist(list):
    """Convert each element of a sequence to ``str``.

    Parameters
    ----------
    list : sequence
        Values to stringify.

    Returns
    -------
    newlist : list of str
        ``str`` of each element.
    """
    newlist = []
    for i in range(len(list)):
        newlist.append(str(list[i]))
    return newlist

def find_best_dx(displ_params, free_params, goal, i, P, minchi, merged_list, verbose, sign_to_use = 1.,):
    """Scale one parameter step so Delta-chi2 is near ``goal``.

    Parameters
    ----------
    displ_params : list of float
        Characteristic scales for free parameters.
    free_params : list of int
        Indices of free parameters in ``P[0]``.
    goal : float
        Target |chi2 - minchi|.
    i : int
        Parameter index to step.
    P : sequence of ndarray
        Simplex; ``P[0]`` is the current minimum.
    minchi : float
        Chi-squared at ``P[0]``.
    merged_list : list
        Arguments for ``f``.
    verbose : bool
        If True, print the search.
    sign_to_use : float, optional
        Step sign. Default is 1.

    Returns
    -------
    dx : float or None
        Scaled step, or None if 100 tries fail.
    """
    dx_scale_max = -1e6
    dx_scale_min = 1e6

    dx_scale = 1.
    dP = zeros(len(P[0]), dtype=float64)
    triesfordx = 0

    dP[i] = displ_params[free_params.index(i)]*dx_scale*sign_to_use
    fPdP = f(P[0] + dP, merged_list)

    while abs(fPdP - minchi) > 2.*goal or abs(fPdP - minchi) < goal/2.:
        if verbose:
            print(i, dx_scale, dx_scale_min, dx_scale_max, fPdP)

        if abs(fPdP - minchi) < goal/2.: # point is too close to chi2 minimum
            dx_scale_min = min([dx_scale_min, dx_scale])
            dx_scale *= 2.0

        if abs(fPdP - minchi) > 2.*goal: # point is too far away from chi2 minmum
            dx_scale_max = max([dx_scale_max, dx_scale])
            dx_scale /= 2.0

        if dx_scale_min < dx_scale_max:
            dx_scale = (dx_scale_max + dx_scale_min)/2.


        dP[i] = displ_params[free_params.index(i)]*dx_scale*sign_to_use
        fPdP = f(P[0] + dP, merged_list)

        triesfordx += 1

        if triesfordx > 100:
            print("Couldn't get dx, i = ", i)
            return None
    return displ_params[free_params.index(i)]*dx_scale*sign_to_use


def secderiv(P, merged_list, displ_list, goal, verbose = True): # goal is delta chi2 from minimum, sqrt(goal) is about the sigma
    """Finite-difference Hessian (weight matrix) at the minimum.

    Parameters
    ----------
    P : sequence of ndarray
        Simplex; ``P[0]`` is the current minimum.
    merged_list : list
        Arguments for ``f``.
    displ_list : sequence of float
        Characteristic scales; zeros mark fixed parameters.
    goal : float
        Target Delta-chi2 used to set step sizes.
    verbose : bool, optional
        If True, print diagnostics. Default is True.

    Returns
    -------
    result : list
        ``[W, Pcollection, Fcollection]`` weight matrix and the
        sampled points / chi-squared values.
    """
    if verbose:
        print("goal ", goal)

    free_params = []
    displ_params = []
    for i in range(len(displ_list)):
        if displ_list[i] != 0:
            free_params.append(i)
            displ_params.append(displ_list[i]/10.)
    if verbose:
        print("free_params ", free_params)
        print("displ_params ", displ_params)

    W = zeros([len(free_params)]*2, dtype=float64)

    minchi = f(P[0], merged_list)
    dx = zeros(len(free_params), dtype=float64)


    for i in free_params:
        tmp_dx = find_best_dx(displ_params = displ_params, free_params = free_params, goal = goal, i = i, P = P, minchi = minchi, merged_list = merged_list, verbose = verbose, sign_to_use = 1.)
        if tmp_dx == None:
            print("Flipping sign!")
            tmp_dx = find_best_dx(displ_params = displ_params, free_params = free_params, goal = goal, i = i, P = P, minchi = minchi, merged_list = merged_list, verbose = verbose, sign_to_use = -1.)
        if tmp_dx == None:
            print("Tried sign flip, gave up!")
            sys.exit(1)

        dx[free_params.index(i)] = tmp_dx
        if verbose:
            print("dx[free_params.index(i)], ", dx[free_params.index(i)])
    if verbose:
        print("dx ", dx)

    F0 = f(P[0], merged_list)

    Pcollection = [P[0]]
    Fcollection = [f(P[0], merged_list)]

    for i in free_params:
        if verbose:
            print(i)
        for j in free_params:

            if j >= i:
                dP1 = zeros(len(P[0]), dtype=float64)
                dP1[i] = dx[free_params.index(i)]
                dP2 = zeros(len(P[0]), dtype=float64)
                dP2[j] = dx[free_params.index(j)]

                F0 = f(P[0] - (dP1 + dP2)*0.5, merged_list)
                F1 = f(P[0] + dP1 - (dP1 + dP2)*0.5, merged_list)
                F12 = f(P[0] + dP1 + dP2 - (dP1 + dP2)*0.5, merged_list)
                F2 = f(P[0] + dP2 - (dP1 + dP2)*0.5, merged_list)

                Pcollection.append(P[0] + dP1)
                Fcollection.append(F1)
                Pcollection.append(P[0] + dP2)
                Fcollection.append(F2)
                Pcollection.append(P[0] + dP1 + dP2)
                Fcollection.append(F12)

                W[free_params.index(i), free_params.index(j)] = (F12 - F1 - F2 + F0)/(dx[free_params.index(i)]*dx[free_params.index(j)])
                W[free_params.index(j), free_params.index(i)] = W[free_params.index(i), free_params.index(j)]


    W /= 2.0

    if verbose:
        print("Weight Matrix ", W)
    return [W, Pcollection, Fcollection]




def fillindx(dx, free_params, displ_list):
    """Scatter free-parameter steps into a full-length vector.

    Parameters
    ----------
    dx : sequence of float
        Steps for free parameters only.
    free_params : sequence of int
        Indices of those free parameters.
    displ_list : sequence
        Full-length scale list (defines output length).

    Returns
    -------
    tmp_dx : ndarray
        Full parameter step with zeros on fixed indices.
    """
    tmp_dx = zeros(  len(displ_list), dtype=float64)


    for i in range(len(free_params)):
        tmp_dx[free_params[i]] = dx[i]
    return tmp_dx



def better_secderiv(P, merged_list, displ_list, goal): # goal is delta chi2 from minimum, sqrt(goal) is about the sigma
    """Eigenvector-rotated finite-difference Hessian.

    Parameters
    ----------
    P : sequence of ndarray
        Simplex; ``P[0]`` is the current minimum.
    merged_list : list
        Arguments for ``f``.
    displ_list : sequence of float
        Characteristic scales; zeros mark fixed parameters.
    goal : float
        Target Delta-chi2 used to normalize steps.

    Returns
    -------
    W : ndarray
        Symmetric weight matrix in the original parameter basis.
    """
    print("goal ", goal)


    free_params = []
    displ_params = []
    for i in range(len(displ_list)):
        if displ_list[i] != 0:
            free_params.append(i)
            displ_params.append(abs(displ_list[i]))
    print("free_params ", free_params)
    print("displ_params ", displ_params)

    W = zeros([len(free_params)]*2, dtype=float64)

    minchi = f(P[0], merged_list)

    dx = []
    for i in range(len(free_params)):
        dx.append(  zeros(len(free_params), dtype=float64)  )
        dx[i][i] = displ_params[i]






    for k in range(2):


        print("dx ")
        print(dx)

        for i in range(len(free_params)): # Normalize the dxs
            scale = 1. # scale factor for dx[i]

            scale_max = 1.e10
            scale_min = 0.0

            triesforscale = 0


            tmp_dx = fillindx(dx[i], free_params, displ_list)

            fPdP = f(P[0] + scale*tmp_dx, merged_list)

            while abs(fPdP - minchi) > 2.*goal or abs(fPdP - minchi) < goal/2.:
                #print i, tmp_dx, tmp_max, tmp_min, f(P[0] + dP, merged_list)
                if abs(fPdP - minchi) < goal/2.: # too close to minimum
                    scale_min = max(scale_min, scale) # must be at least this far away
                    scale *= 2.0

                if abs(fPdP - minchi) > 2.*goal:
                    scale_max = min(scale_max, scale)
                    scale /= 2.0

                if scale_max != 1.e10 and scale_min != 0.0:
                    scale = (scale_max + scale_min)/2.


                fPdP = f(P[0] + tmp_dx*scale, merged_list)

                if abs(fPdP - minchi) <= 2.*goal and abs(fPdP - minchi) >= goal/2.:
                    dx[i] *= scale

                triesforscale += 1

                if triesforscale > 100:
                    print("Couldn't get dx, i = ", i)
                    sys.exit(1)

            print("dx[i], ", dx[i])
        print("dx ", dx)


        for i in range(len(free_params)):
            for j in range(len(free_params)):

                tmp_dx1 = fillindx(dx[i], free_params, displ_list)
                tmp_dx2 = fillindx(dx[j], free_params, displ_list)

                pt0 = P[0]
                pt1 = P[0] + tmp_dx1
                pt2 = P[0] + tmp_dx2
                pt3 = P[0] + tmp_dx1 + tmp_dx2

                W[i, j] = (
                    f(pt0, merged_list) - f(pt1, merged_list) - f(pt2, merged_list) + f(pt3, merged_list)
                    )/(
                    sqrt(dot(tmp_dx1, tmp_dx1))*
                    sqrt(dot(tmp_dx2, tmp_dx2)))

                W[j, i] = W[i, j]
                # I guess this line explicitly enforces symmetry

        print("Weight Matrix iter ", k)
        print(W)

        eig_vec = linalg.eig(W)[1]
        print("eig_vec")
        print(eig_vec)


        dx = eig_vec



    W = dot(transpose(dx), dot(W, linalg.inv(transpose(dx))))
    W /= 2.0
    print("Weight Matrix ")
    print(W)




    return W





def linfit(x1, y1, x2, y2, targ, limit1, limit2):
    """Linear interpolation of x at a target y, clipped to limits.

    Parameters
    ----------
    x1, y1 : float
        First sample.
    x2, y2 : float
        Second sample.
    targ : float
        Target y value.
    limit1, limit2 : float
        Allowed x bounds; the guess is clipped to their interval.

    Returns
    -------
    bestguess : float
        Interpolated, clipped x.
    """
    print("linfit ", [x1, y1], [x2, y2])
    slope = (y1 - y2)/(x1 - x2)
    inter = (x1*y2 - x2*y1)/(x1 - x2)


    bestguess = (targ - inter)/slope

    if bestguess > limit1 and bestguess > limit2: # too high
        bestguess = max(limit1, limit2)

    if bestguess < limit1 and bestguess < limit2: # too low
        bestguess = min(limit1, limit2)

    return bestguess

def minos_f(ministarts, minioffsets, merged_list, dx, pos):
    """Minimize chi-squared with one parameter (or direction) offset.

    Parameters
    ----------
    ministarts : sequence of array-like
        Starting parameter vectors.
    minioffsets : sequence of array-like
        Nelder-Mead scales for each start.
    merged_list : list
        Arguments for ``miniNM``.
    dx : float or ndarray
        Offset applied at ``pos``.
    pos : int or ndarray
        Parameter index, or a direction vector.

    Returns
    -------
    result : list
        ``[bestF, bestP]``; NaN chi-squared becomes 1e20.
    """

    bestF = -1

    tmpstarts = array(ministarts, dtype=float64)

    try:
        len(pos)
        tmpstarts += pos*dx

        if any(tmpstarts*pos != tmpstarts[0]*pos):
            print("tmpstarts are conflicting!")
            print("tmpstarts ", tmpstarts)
            print("ministarts ", ministarts)
            sys.exit(1)
    except:
        tmpstarts[:,pos] += dx

        if any(tmpstarts[:,pos] != tmpstarts[0,pos]):
            print("tmpstarts are conflicting!")
            print("tmpstarts ", tmpstarts)
            print("ministarts ", ministarts)
            sys.exit(1)

    tmpstarts = tmpstarts.tolist()

    for i in range(len(ministarts)):
        [P, F] = miniNM(tmpstarts[i], [1.e-6, 1.e-8], merged_list, minioffsets[i], 0)
        #[P, F] = miniNM(tmpstarts[i], [1.e-8, 1.e-10], merged_list, minioffsets[i], 0)


        if F[0] < bestF or bestF == -1:
            bestF = F[0]
            bestP = P[0]
        if isnan(bestF):
            print("Nan!")
            return [1.e20, P[0]]


    return [bestF, bestP]




def minos(Pmins, minioffsets, chi2fn, dx, targetchi2, pos, minichi2, inlimit = lambda x: 1, passdata = None): #Pmins, minioffsets are lists of starting conditions
    """This is the version to use, not the newer one.

    Parameters
    ----------
    Pmins : sequence of array-like
        Starting parameter vectors.
    minioffsets : sequence of array-like
        Nelder-Mead scales for each start.
    chi2fn : callable
        Chi-squared function ``chi2fn(P, passdata)``.
    dx : float
        Initial offset guess at ``pos``.
    targetchi2 : float
        Chi-squared to reach (typically min + 1).
    pos : int or ndarray
        Parameter index or direction passed to ``minos_f``.
    minichi2 : float
        Previously obtained minimum chi-squared.
    inlimit : callable, optional
        Bound check ``inlimit(P)``. Default always returns 1.
    passdata : object, optional
        Extra data forwarded to ``chi2fn``. Default is None.

    Returns
    -------
    result : list
        ``[dx, bestP]``. ``dx`` is 0 if the start was not
        converged, or 1e100 if the search diverged.
    """
    merged_list = [chi2fn, inlimit]
    merged_list.extend([passdata])

    toohigh = 0.0
    toolow = 0.0
    toohighchi2 = 0.0
    toolowchi2 = 0.0
    print("targetchi2 ", targetchi2)

    [cur_chi, bestP] = minos_f(Pmins, minioffsets, merged_list, dx, pos)
    if cur_chi < minichi2:
        print("You didn't converge the starting fit!")
        print(bestP)
        return [0., bestP]

    if cur_chi == 1000000:
        print("Minos Start Error!")
        sys.exit(1)

    dxscale = 1.

    chi2list = []

    minostries = 0

    while abs(cur_chi - targetchi2) > 0.000001 and abs(toohigh - toolow) > 0.00001*abs(toohigh) or toohigh == 0.0 or toolow == 0.0:

        dxscale *= 1.5
        print("[abs(cur_chi - targetchi2), max(abs(toohigh - toolow))] ", [abs(cur_chi - targetchi2), abs(toohigh - toolow)])

        chi2list.append([abs(cur_chi - targetchi2), dx, cur_chi])
        chi2list.sort() # low to high

        if cur_chi > targetchi2:
            print(cur_chi, " > ", targetchi2)
            toohigh = dx

            if toohigh == 0.0 or toolow == 0.0:
                dx /= dxscale
            toohighchi2 = cur_chi
        else:
            print(cur_chi, " <= ", targetchi2)
            toolow = dx

            if toohigh == 0.0 or toolow == 0.0:
                dx *= dxscale
            toolowchi2 = cur_chi
        if toohigh != 0.0 and toolow != 0.0:

            print("chi2list [abs(cur_chi - targetchi2), dx, cur_chi] ",chi2list)

            if minostries < 15:
                dx = linfit(chi2list[0][1], chi2list[0][2], chi2list[1][1], chi2list[1][2], targetchi2,
                            0.9*toolow + 0.1*toohigh,
                            0.9*toohigh + 0.1*toolow)
                print("dxlinfit ", dx)
            else:
                dx = (toohigh + toolow)/2.
                print("dx the slow way ", dx)


        [cur_chi, bestP] = minos_f(Pmins, minioffsets, merged_list, dx, pos)
        if cur_chi < minichi2:
            print("You didn't converge the starting fit!")
            print(bestP)
            return [0., bestP]
        print("toohigh, toolow, dx, cur_chi ", toohigh, toolow, dx, cur_chi)
        if isinf(dx):
            return [1.e100, None]
        minostries += 1

    print("Finished getting dx")
    return [dx, bestP]



def better_minos(P0, Pstart, minioffset, merged_list, dx, target_chi2, verbose):
    """Minos error along ``dx`` via a penalized Nelder-Mead fit.

    Parameters
    ----------
    P0 : ndarray
        Best-fit parameters.
    Pstart : array-like
        Starting vector for the constrained fit.
    minioffset : array-like
        Nelder-Mead scales.
    merged_list : list
        ``[chi2fn, inlimit, ...]`` used by ``miniNM``.
    dx : ndarray
        Direction along which the error is measured.
    target_chi2 : float
        Target chi-squared on the error contour.
    verbose : bool
        Passed to ``miniNM``.

    Returns
    -------
    result : list
        ``[signed_distance, P - P0, chi2]``.
    """
    print("target_chi2 ", target_chi2)

    newmerged_list = copy.deepcopy(merged_list)
    minos_params = [target_chi2, dx, P0, merged_list[0]]
    newmerged_list.append(minos_params)


    newmerged_list[0] = better_minos_chi2fn

    [P, F] = miniNM(Pstart, [1.e-6, 0.], newmerged_list, minioffset, verbose)

    return [dot(P[0] - P0, dx)/sqrt(dot(dx, dx)), P[0] - P0, merged_list[0](P[0], merged_list[2:])]

def better_minos_chi2fn(P, merged_list):
    """Penalized chi-squared used by ``better_minos``.

    Parameters
    ----------
    P : ndarray
        Trial parameters.
    merged_list : list
        Standard merged list plus a trailing
        ``[target_chi2, dx, P0, chi2fn]``.

    Returns
    -------
    chi2 : float
        Penalized chi-squared, or 0 if the gradient is huge.
    """
    minos_params = merged_list[-1]

    [target_chi2, dx, P0, chi2fn] = minos_params

    chi2 = chi2fn(P, merged_list[:-1])


    gradient = -dot(P - P0, dx)/dot(dx, dx)
    if abs(gradient) > 1.e2:
        return 0.

    # 1.e5 assures chi2 is positive
    return chi2 + smoothprior(chi2 - target_chi2) + gradient + 1.e5



def improve(pf, merged_list):#P is sorted lowest chi2 to highest
    """One Nelder-Mead reflection / expansion / contraction step.

    Parameters
    ----------
    pf : list
        ``[P, F]`` simplex sorted so ``F[0]`` is best.
    merged_list : list
        ``[chi2fn, inlimit, ...]``.

    Returns
    -------
    pf : list
        Updated ``[P, F]``.
    """
    [P, F] = pf


    M = sum(P[:-1], axis = 0)/len(P[:-1])




    W = P[-1]
    fW = F[-1]

    R = M + M - W
    E = R + (R - M)

    if merged_list[1](E):
        fE = f(E, merged_list)
        if fE < fW:
            P[-1] = E
            F[-1] = fE
            return [P, F]

    if merged_list[1](R):
        fR = f(R, merged_list)
        if fR < fW:
            P[-1] = R
            F[-1] = fR
            return [P, F]


    C1 = 0.5*(M + W)
    C2 = 0.5*(M + R)

    if merged_list[1](C1):
        fC1 = f(C1, merged_list)
        if fC1 < fW:
            P[-1] = C1
            F[-1] = fC1
            return [P, F]

    if merged_list[1](C2):
        fC2 = f(C2, merged_list)
        if fC2 < fW:
            P[-1] = C2
            F[-1] = fC2
            return [P, F]

    for i in range(1,len(P)):
        P[i] = 0.5*(P[0] + P[i])
        F[i] = f(P[i], merged_list)

    return [P, F]





def get_start(P0, displ_list, merged_list):
    """Build the initial Nelder-Mead simplex around ``P0``.

    Parameters
    ----------
    P0 : sequence of float
        Starting parameters.
    displ_list : list of float
        Characteristic scales; zeros mark fixed parameters.
    merged_list : list
        ``[chi2fn, inlimit, ...]``.

    Returns
    -------
    pf : list
        ``[P, F]`` simplex, or a short list if a vertex is
        out of bounds.
    """
    P = array([P0]*(len(displ_list) - displ_list.count(0.) + 1), dtype=float64)

    F = [f(P[0], merged_list)]

    j = 1
    for i in range(len(displ_list)):
        if displ_list[i] != 0.:

            P[j,i] += displ_list[i]

            if merged_list[1](P[j]) == 1: # merged_list[1] is inlimit
                F.append(f(P[j], merged_list))
            else:
                print("Changing sign! ", displ_list[i])
                P[j,i] -= 2.*displ_list[i]

                if merged_list[1](P[j]) == 1: # merged_list[1] is inlimit
                    print("Change worked!")
                    F.append(f(P[j], merged_list))
                else:
                    print("start out of range!")
                    print(P[j])
                    return [P, F]
            j += 1


    [P, F] = listsort([P, F])

    return [P, F]



def miniNM(P0, e, merged_list, displ_list, verbose, maxruncount = 15, negativewarning = True, maxiter = 100000):
    """Nelder-Mead minimization with optional restarts.

    Parameters
    ----------
    P0 : sequence of float
        Starting parameters.
    e : sequence of float
        ``[abs_tol, rel_tol]`` convergence thresholds.
    merged_list : list
        ``[chi2fn, inlimit, passdata, ...]``.
    displ_list : sequence of float
        Characteristic scales; zeros mark fixed parameters.
    verbose : int
        1 prints each step; -1 is silent; other values print
        the iteration summary.
    maxruncount : int, optional
        Maximum simplex restarts. Default is 15.
    negativewarning : bool, optional
        If True, abort on a large negative chi-squared.
        Default is True.
    maxiter : int, optional
        Maximum iterations per restart. Default is 100000.

    Returns
    -------
    pf : list
        ``[P, F]`` final simplex (best at index 0).
    """
    runcount = 0

    print("maxruncount ", maxruncount)


    old_F = -1.
    F = [-2.]

    while runcount < maxruncount and old_F != F[0]:
        [P, F] = get_start(P0, displ_list, merged_list)
        if len(F) != len(P): # Started against a limit
            print("Returning starting value!")
            return [array([P0], dtype=float64),
                    array([f(array(P0, dtype=float64), merged_list)], dtype=float64)]
        old_F = F[0]

        k = 1

        noimprovement = 0
        noimprove_F = -1.

        if runcount == 0:
            tmpe = e[0]/10.
            tmpe2 = e[1]/10.
        else:
            tmpe = e[0] # Just checking previous result
            tmpe2 = e[1]


        while (F[-1] > F[0] + tmpe and
               k < maxiter and
               noimprovement < 200 and
               max(abs(  (P[0] - P[-1])/max(max(P[0]), 1.e-10)  )) > tmpe2 ) or k < 2:

            last_F = F[0]
            [P, F] = improve([P, F], merged_list) # Run an iteration
            [P, F] = listsort([P, F])


            if last_F == F[0] or F[0] == old_F:
                noimprovement += 1
            else:
                noimprovement = 0
                tmpe = e[0]/10. # If improvement, run extra
                tmpe2 = e[1]/10.


            if verbose == 1:
                print(P[0], F[0], F[-1] - F[0], k, noimprovement)

            if F[0] < -1.e-8 and negativewarning:
                print("F ", F)
                print("P ", P)
                print("Negative Chi2")
                sys.exit(1.)

            k += 1


        if verbose != -1:
            print("iter F[0]", k, F[0])


        P0 = P[0].tolist()

        runcount += 1

    return [P, F]

def miniNM_new(ministart, miniscale, passdata, chi2fn = None, residfn = None, inlimit = lambda x: True, verbose = False, maxruncount = 15, negativewarning = False, maxiter = 10000, tolerance = [1.e-8, 0], compute_Cmat = True):
    """User-facing Nelder-Mead wrapper with optional covariance.

    Parameters
    ----------
    ministart : array-like
        Starting parameters.
    miniscale : array-like
        Characteristic scales; zeros mark fixed parameters.
    passdata : object
        Extra data forwarded to ``chi2fn`` / ``residfn``.
    chi2fn : callable or None, optional
        Chi-squared ``chi2fn(P, passdata)``. If None, uses
        ``sum(residfn(P, passdata)**2)``.
    residfn : callable or None, optional
        Residual vector used when ``chi2fn`` is None.
    inlimit : callable, optional
        Bound check ``inlimit(P)``. Default always returns True.
    verbose : bool, optional
        Passed to ``miniNM``. Default is False.
    maxruncount : int, optional
        Maximum simplex restarts. Default is 15.
    negativewarning : bool, optional
        Abort on large negative chi-squared. Default is False.
    maxiter : int, optional
        Maximum iterations per restart. Default is 10000.
    tolerance : list, optional
        ``[abs_tol, rel_tol]`` for ``miniNM``. Default is
        ``[1e-8, 0]``.
    compute_Cmat : bool, optional
        If True, invert the finite-difference Hessian.
        Default is True.

    Returns
    -------
    P : ndarray
        Best-fit parameters.
    F : float
        Best-fit chi-squared.
    Cmat : ndarray or None
        Covariance of free parameters, or None if skipped /
        singular.
    """
    if chi2fn == None:
        chi2fn = lambda x, y: (residfn(x, y)**2.).sum()

    try:
        miniscale = miniscale.tolist()
    except:
        pass

    try:
        ministart = ministart.tolist()
    except:
        pass

    [P, F] = miniNM(ministart, tolerance, [chi2fn, inlimit, passdata], miniscale, verbose = verbose, maxruncount = maxruncount, negativewarning = negativewarning, maxiter = maxiter)

    if compute_Cmat:
        [Wmat, NA, NA] = secderiv(P, [chi2fn, inlimit, passdata], miniscale, 1.e-1, verbose = verbose)
    else:
        Wmat = []

    Cmat = None
    if len(Wmat) > 0:
        if linalg.det(Wmat) != 0:
            Cmat = linalg.inv(Wmat)

    return P[0], F[0], Cmat





def err_from_cov(matrix):
    """Extract sqrt of the diagonal of a covariance matrix.

    Parameters
    ----------
    matrix : ndarray
        Square covariance.

    Returns
    -------
    errs : list of float
        One-sigma errors.
    """
    errs = []
    for i in range(len(matrix)):
        errs.append(sqrt(matrix[i,i]))
    return errs



def _split_passdata(passdata):
    """Return image indices and optional extras from a residual payload.

    Parameters
    ----------
    passdata : object
        Image-index list, or ``(indices, extra_dict)``.

    Returns
    -------
    frames : list of int or None
        Image indices, or None if ``passdata`` is not a frame list.
    extra : dict or None
        Optional extras (e.g. frozen skies).
    """
    extra = None
    frames = passdata
    if (isinstance(passdata, tuple) and len(passdata) == 2
            and isinstance(passdata[1], dict)):
        frames = passdata[0]
        extra = passdata[1]
    if (isinstance(frames, (list, tuple)) and len(frames) > 0
            and all(isinstance(x, (int, integer)) for x in frames)):
        return list(frames), extra
    return None, extra


def _use_frame_jacobian(n_free, n_frames, datalen):
    """True when finite-difference columns should be mapped over frames.

    SN-only fits have a few free parameters and many stamps, so
    column-parallel ``pool.map`` leaves most workers idle. Galaxy
    fits have hundreds of coefficients and stay column-parallel.

    Parameters
    ----------
    n_free : int
        Number of free parameters.
    n_frames : int or None
        Number of image indices in this residual.
    datalen : int
        Length of the residual vector.

    Returns
    -------
    use_frames : bool
        Whether to evaluate one frame per worker.
    """
    if n_frames is None or n_frames < 16 or n_free > 8 or n_free < 1:
        return False
    if datalen < n_frames:
        return False
    return n_frames >= n_free * 4


def _residual_prior_length(n_frames, frame_resid_len, datalen):
    """Infer how many trailing prior rows a one-frame residual carries.

    ``pull_FN`` appends ``2 * n_img`` centroid priors to every
    residual, including a single-frame evaluation. The stacked
    residual is ``n_frames * n_pix + n_prior``, so ``n_prior``
    follows from one frame length and the full ``datalen``.

    Parameters
    ----------
    n_frames : int
        Number of images in the stacked residual.
    frame_resid_len : int
        Length of ``residfn`` for one image.
    datalen : int
        Length of the stacked residual.

    Returns
    -------
    n_prior : int
        Trailing prior count to strip before stacking pixels.
    """
    if n_frames <= 1:
        return min(2, int(frame_resid_len))
    n_prior = int(round(
        (n_frames * float(frame_resid_len) - datalen)
        / float(n_frames - 1)))
    if n_prior < 0 or n_prior >= int(frame_resid_len):
        return min(2, int(frame_resid_len))
    return n_prior


def _jacobian_one_frame(args):
    """Finite-difference residual columns for one image index.

    Parameters
    ----------
    args : tuple
        ``(residfn, params, displ_list, unpad_params, offsets,
        frame_i, extra)``.

    Returns
    -------
    r0 : ndarray
        Base residual, including centroid priors.
    cols : ndarray
        ``(len(r0), n_free)`` finite-difference columns.
    """
    residfn, params, displ_list, unpad_params, offsets, frame_i, extra = args
    if extra is not None:
        wrap = [([frame_i], extra)]
    else:
        wrap = [[frame_i]]
    r0 = array(residfn(params, wrap), dtype=float64)
    n_free = len(unpad_params)
    cols = empty((r0.size, n_free), dtype=float64, order='F')
    for j in range(n_free):
        dparams = array(unpad_params, dtype=float64, copy=True)
        dparams[j] += offsets[j]
        trial = get_pad_params(dparams, displ_list, params)
        rp = array(residfn(trial, wrap), dtype=float64)
        cols[:, j] = (rp - r0) / offsets[j]
    return r0, cols


# Start L-M
def Jacobian(modelfn, unpad_offsetparams, merged_list, unpad_params,
    displ_list, params, datalen, use_dense_J, pool = None):
    """Finite-difference Jacobian of a residual function.

    Parameters
    ----------
    modelfn : callable
        Residual function. Called as ``modelfn(P, merged_list)``
        or ``modelfn((P, merged_list))`` when ``pool`` is set.
    unpad_offsetparams : ndarray
        Step sizes for free parameters.
    merged_list : list
        Extra arguments forwarded to ``modelfn``.
    unpad_params : ndarray
        Current free-parameter values.
    displ_list : ndarray
        Full-length scales; nonzero entries mark free parameters.
    params : ndarray
        Full parameter vector used as the pad template.
    datalen : int
        Length of the residual vector.
    use_dense_J : bool
        If True, return a Fortran-order dense array; otherwise
        a CSR sparse matrix.
    pool : multiprocessing.Pool or None, optional
        If set, evaluate columns (or frames) in parallel.
        Default is None.

    Returns
    -------
    J : ndarray or scipy.sparse.csr_matrix
        Jacobian with shape ``(datalen, n_free)``.
    """
    passdata = merged_list[0] if merged_list else None
    frames, extra = _split_passdata(passdata)
    n_frames = None if frames is None else len(frames)
    if _use_frame_jacobian(len(unpad_params), n_frames, datalen):
        jobs = [(modelfn, params, displ_list, unpad_params,
                 unpad_offsetparams, fi, extra) for fi in frames]
        if pool is None:
            parts = [_jacobian_one_frame(job) for job in jobs]
        else:
            parts = pool.map(_jacobian_one_frame, jobs)
        if use_dense_J:
            J = zeros([datalen, len(unpad_params)], dtype=float64, order='F')
        else:
            J = zeros([datalen, len(unpad_params)], dtype=float64)
        n_prior = _residual_prior_length(
            n_frames, parts[0][0].size, datalen)
        n_pix = parts[0][0].size - n_prior
        row = 0
        for _r0, cols in parts:
            J[row:row + n_pix, :] = cols[:n_pix, :]
            row += n_pix
        if not use_dense_J:
            J = lil_matrix(J)
            J = J.tocsr()
        return J

    if use_dense_J:
        J = zeros([datalen, len(unpad_params)], dtype=float64, order = 'F')
    else:
        J = zeros([datalen, len(unpad_params)], dtype=float64)#, order = 'F')

    if pool == None:
        base_mod_list = modelfn(get_pad_params(unpad_params,
            displ_list, params), merged_list)
    else:
        base_mod_list = modelfn((get_pad_params(unpad_params,
            displ_list, params), merged_list))

    if pool == None:
        for j in range(len(unpad_params)):
            dparams = copy.deepcopy(unpad_params)
            dparams[j] += unpad_offsetparams[j]
            J[:,j] = (modelfn(
                get_pad_params(dparams, displ_list, params), merged_list) - base_mod_list)/unpad_offsetparams[j]
    else:
        arg_list = []
        for j in range(len(unpad_params)):
            dparams = copy.deepcopy(unpad_params)
            dparams[j] += unpad_offsetparams[j]
            arg_list.append((get_pad_params(dparams, displ_list, params), merged_list))

        Jtmp = pool.map(modelfn, arg_list)

        Jtmp = [(Jtmp[j] - base_mod_list)/unpad_offsetparams[j] for j in range(len(unpad_params))]
        J = transpose(array(Jtmp))


    if not use_dense_J:
        J = lil_matrix(J)
        J = J.tocsr()

    return J



def get_pad_params(unpad_params, displ_list, params):
    """Scatter free parameters back into the full vector.

    Parameters
    ----------
    unpad_params : ndarray
        Values of free parameters only.
    displ_list : ndarray
        Scales; nonzero entries mark free parameters.
    params : ndarray
        Full parameter vector used as the template.

    Returns
    -------
    pad_params : ndarray
        Full vector with free entries replaced.
    """
    pad_params = copy.deepcopy(params)

    inds = where(displ_list != 0)
    pad_params[inds] = unpad_params
    return pad_params



def get_unpad_params(pad_params, displ_list):
    """Extract free parameters from a full vector.

    Parameters
    ----------
    pad_params : ndarray
        Full parameter vector.
    displ_list : ndarray
        Scales; nonzero entries mark free parameters.

    Returns
    -------
    unpad_params : ndarray
        Free-parameter subset.
    """

    unpad_params = copy.deepcopy(pad_params)

    unpad_params = unpad_params.compress(displ_list != 0)

    return unpad_params


def chi2fromresid(resid, Wmat):
    """Chi-squared from a residual vector and optional weight matrix.

    Parameters
    ----------
    resid : ndarray
        Residual vector.
    Wmat : ndarray or None
        Residual weight matrix. ``None`` means identity.

    Returns
    -------
    chi2 : float
        Weighted chi-squared, or 1e100 if the result is NaN.
    """
    if Wmat == None:
        chi2 = sum(resid**2.)
    else:
        chi2 = dot(dot(resid, Wmat), resid)

    if isnan(chi2):
        print("nan found! ", resid, Wmat)
        return 1.e100
    else:
        return chi2


def miniLM(params, orig_merged_list, displ_list, verbose, maxiter = 150,
    maxlam = 100000, Wmat = None, jacobian_name = "Jacob.fits",
    return_wmat = False, use_dense_J = False, pool = None,
    save_jacobian = True):
    """Levenberg-Marquardt minimization of a residual vector.

    Parameters
    ----------
    params : array-like
        Starting full parameter vector.
    orig_merged_list : list
        ``[residfn, inlimit_placeholder, passdata, ...]``. The
        first two entries are stripped; ``residfn`` is called as
        ``residfn(P, merged_list)`` or ``residfn((P, merged_list))``.
    displ_list : array-like
        Characteristic scales; zeros mark fixed parameters.
    verbose : bool
        If True, print iteration diagnostics.
    maxiter : int, optional
        Maximum accepted steps. Default is 150.
    maxlam : float, optional
        Maximum damping parameter. Default is 100000.
    Wmat : ndarray or None, optional
        Residual weight matrix. ``None`` means identity.
    jacobian_name : str, optional
        FITS path used when saving the Jacobian.
        Default is ``Jacob.fits``.
    return_wmat : bool, optional
        If True, append ``JtJ`` to the return list. Default is False.
    use_dense_J : bool, optional
        Use a dense Jacobian. Default is False.
    pool : multiprocessing.Pool or None, optional
        Optional worker pool for Jacobian columns.
    save_jacobian : bool, optional
        Write the last Jacobian to ``jacobian_name``. Default is True.

    Returns
    -------
    result : list
        ``[P, F]`` or ``[P, F, JtJ]`` if ``return_wmat``. ``P`` is
        shape ``(1, npar)``; ``F`` holds chi-squared.
    """

    params = array(params, dtype=float64)
    displ_list = array(displ_list, dtype=float64)

    # fix_list -- 1 = fix

    merged_list = orig_merged_list
    #merged_list = copy.deepcopy(orig_merged_list)
    modelfn = orig_merged_list[0]
    del merged_list[0]
    del merged_list[0] #placeholder for inlimit

    lam = 1.e-6
    lamscale = 2.



    converged = 0

    if pool == None:
        curchi2 = modelfn(params, merged_list)
    else:
        curchi2 = modelfn((params, merged_list))

    unpad_offsetparams = get_unpad_params(array(displ_list, dtype=float64),
        displ_list)*1.e-6


    unpad_params = get_unpad_params(params, displ_list)
    if verbose:
        print("unpad_params ", unpad_params)

    itercount = 0
    was_just_searching = 0
    while lam < maxlam and itercount < maxiter:
        itercount += 1

        if verbose:
            print(len(unpad_offsetparams), len(unpad_params),
                len(displ_list), len(params), len(curchi2))
        if not was_just_searching:
            Jacob = Jacobian(modelfn, unpad_offsetparams, merged_list,
                unpad_params, displ_list, params, len(curchi2),
                use_dense_J, pool = pool)
        was_just_searching = 0

        if verbose:
            print("Jacob.shape ", Jacob.shape)
        Jacobt = transpose(Jacob)

        if verbose:
            print("Dot start ", time.asctime())
        if Wmat == None:
            JtJ = Jacobt.dot(Jacob)
            if not use_dense_J:
                JtJ = JtJ.todense()
        else:
            try:
                JtJ = Jacobt.dot(transpose(Jacobt.dot(Wmat)))
            except:
                print("Couldn't do dot product!")
                print("Sizes ", Jacobt.shape, Wmat.shape)
                sys.exit(1)
        if verbose:
            print("Dot end ", time.asctime())



        JtJ_lam = copy.deepcopy(JtJ)

        for i in range(len(JtJ)):
            JtJ_lam[i,i] *= (1. + lam)
        try:
            if Wmat == None:
                delta1 = -linalg.solve(JtJ_lam, Jacobt.dot(curchi2))
            else:
                delta1 = -linalg.solve(JtJ_lam, Jacobt.dot(dot(Wmat, curchi2)))
        except:

            print("Uninvertible Matrix!")
            if save_jacobian:
                if not use_dense_J:
                    save_img(Jacob.todense(), jacobian_name)
                else:
                    save_img(Jacob, jacobian_name)

            return [array([get_pad_params(unpad_params, displ_list, params)], dtype=float64),
                    array([chi2fromresid(curchi2, Wmat), -1], dtype=float64)] + [Jacob.todense()]*return_wmat

        JtJ_lam2 = copy.deepcopy(JtJ)

        for i in range(len(JtJ)):
            JtJ_lam2[i,i] *= (1. + lam/lamscale)
        if Wmat == None:
            delta2 = -linalg.solve(JtJ_lam2, Jacobt.dot(curchi2))
        else:
            delta2 = -linalg.solve(JtJ_lam2, Jacobt.dot(dot(Wmat, curchi2)))

        unpad_params1 = get_pad_params(unpad_params + delta1, displ_list, params)
        unpad_params2 = get_pad_params(unpad_params + delta2, displ_list, params)

        if pool == None:
            chi2_1 = modelfn(unpad_params1, merged_list)
            chi2_2 = modelfn(unpad_params2, merged_list)
        else:
            chi2_1 = modelfn((unpad_params1, merged_list))
            chi2_2 = modelfn((unpad_params2, merged_list))


        if chi2fromresid(chi2_2, Wmat) < chi2fromresid(curchi2, Wmat):
            curchi2 = chi2_2
            unpad_params = unpad_params + delta2
            lam /= lamscale

        elif chi2fromresid(chi2_1, Wmat) < chi2fromresid(curchi2, Wmat):
            curchi2 = chi2_1
            unpad_params = unpad_params + delta1
        else:

            itercount -= 1
            was_just_searching = 1

            while (chi2fromresid(chi2_1, Wmat) >= chi2fromresid(curchi2, Wmat) and lam < maxlam) or isnan(chi2fromresid(chi2_1, Wmat)):

                if verbose:
                    print("Searching... ", lam)
                lam *= lamscale

                JtJ_lam = copy.deepcopy(JtJ)

                for i in range(len(JtJ)):
                    JtJ_lam[i,i] *= (1. + lam)

                if Wmat == None:
                    delta1 = -linalg.solve(JtJ_lam, Jacobt.dot(curchi2))
                else:
                    delta1 = -linalg.solve(JtJ_lam, Jacobt.dot(dot(Wmat, curchi2)))

                unpad_params1 = get_pad_params(unpad_params + delta1, displ_list, params)
                if pool == None:
                    chi2_1 = modelfn(unpad_params1, merged_list)
                else:
                    chi2_1 = modelfn((unpad_params1, merged_list))



        if verbose:
            print("itercount, unpad_params, lam, curchi2 ", itercount, unpad_params, lam, chi2fromresid(curchi2, Wmat))

    if save_jacobian:
        if not use_dense_J:
            save_img(Jacob.todense(), jacobian_name)
        else:
            save_img(Jacob, jacobian_name)

    return [
        array([get_pad_params(unpad_params, displ_list, params)],dtype=float64),
              array([chi2fromresid(curchi2, Wmat)],dtype=float64)] + [JtJ]*return_wmat


def miniLM_new(ministart, miniscale, residfn, passdata, verbose = False, maxiter = 150, maxlam = 100000, Wmat = None, jacobian_name = "Jacob.fits", use_dense_J = False, return_Cmat = True, pad_Cmat = False, pool = None, save_jacobian = False):
    """User-facing Levenberg-Marquardt wrapper with covariance.

    Parameters
    ----------
    ministart : array-like
        Starting parameters.
    miniscale : array-like
        Characteristic scales; zeros mark fixed parameters.
    residfn : callable
        Residual ``residfn(P, passdata)`` (or pooled tuple form).
    passdata : object
        Extra data forwarded to ``residfn``.
    verbose : bool, optional
        Print LM diagnostics. Default is False.
    maxiter : int, optional
        Maximum accepted steps. Default is 150.
    maxlam : float, optional
        Maximum damping parameter. Default is 100000.
    Wmat : ndarray or None, optional
        Residual weight matrix. Default is None.
    jacobian_name : str, optional
        FITS path for an optional Jacobian dump.
    use_dense_J : bool, optional
        Use a dense Jacobian. Default is False.
    return_Cmat : bool, optional
        Invert ``JtJ`` for a covariance. Default is True.
    pad_Cmat : bool, optional
        Accepted for API compatibility; unused.
    pool : multiprocessing.Pool or None, optional
        Optional worker pool for Jacobian columns.
    save_jacobian : bool, optional
        Write the Jacobian FITS. Default is False.

    Returns
    -------
    P : ndarray
        Best-fit full parameter vector.
    F : float
        Best-fit chi-squared.
    Cmat : ndarray or None
        Covariance of free parameters, or None if skipped /
        singular.
    """
    [P, F, param_wmat] = miniLM(ministart, [residfn, None, passdata], miniscale, verbose, maxiter = maxiter, maxlam = maxlam, Wmat = Wmat, jacobian_name = jacobian_name, return_wmat = True, use_dense_J = use_dense_J, pool = pool, save_jacobian = save_jacobian)


    if len(param_wmat) > 0 and return_Cmat:
        if linalg.det(param_wmat) != 0.:
            Cmat = linalg.inv(param_wmat)
        else:
            print("Determinant is zero!")
            Cmat = None
    else:
        Cmat = None
    return P[0], F[0], Cmat


def _call_residfn(residfn, params, passdata, pool):
    """Evaluate ``residfn`` with the pooled or serial calling convention.

    Parameters
    ----------
    residfn : callable
        Residual function.
    params : ndarray
        Full parameter vector.
    passdata : object
        Extra data (image-index list for photometry).
    pool : object or None
        If set, call ``residfn((params, [passdata]))``.

    Returns
    -------
    resid : ndarray
        Residual vector.
    """
    if pool is None:
        return residfn(params, [passdata])
    return residfn((params, [passdata]))


def jacobian_normal_eqns(residfn, params, displ_list, passdata, pool=None):
    """Finite-difference ``J.T J`` and ``J.T r`` for one residual batch.

    Parameters
    ----------
    residfn : callable
        Residual ``residfn(P, [passdata])`` (or pooled tuple form).
    params : ndarray
        Full parameter vector.
    displ_list : ndarray
        Scales; nonzero entries mark free parameters.
    passdata : object
        Batch forwarded to ``residfn``.
    pool : multiprocessing.Pool or None, optional
        Worker pool for Jacobian columns.

    Returns
    -------
    JtJ : ndarray
        Gram matrix of free parameters, shape ``(n_free, n_free)``.
    Jtr : ndarray
        ``J.T @ resid``, shape ``(n_free,)``.
    resid : ndarray
        Residual vector for this batch.
    """
    params = array(params, dtype=float64)
    displ_list = array(displ_list, dtype=float64)
    unpad_offset = get_unpad_params(displ_list, displ_list) * 1.e-6
    unpad_params = get_unpad_params(params, displ_list)
    resid = array(_call_residfn(residfn, params, passdata, pool),
                  dtype=float64)
    Jacob = Jacobian(residfn, unpad_offset, [passdata], unpad_params,
                     displ_list, params, len(resid), True, pool=pool)
    JtJ = array(transpose(Jacob).dot(Jacob), dtype=float64)
    Jtr = array(transpose(Jacob).dot(resid), dtype=float64).ravel()
    return JtJ, Jtr, resid


def accumulate_normal_eqns(residfn, params, displ_list, batches, pool=None,
                           prepare_passdata=None, verbose=False):
    """Sum ``J.T J`` and ``J.T r`` over residual batches.

    Each batch is discarded after it is accumulated so the peak
    Jacobian memory is one batch, not the full stacked residual.

    Parameters
    ----------
    residfn : callable
        Residual function (same convention as ``miniLM_new``).
    params : ndarray
        Full parameter vector.
    displ_list : ndarray
        Scales; nonzero entries mark free parameters.
    batches : list
        Residual batches (e.g. lists of image indices).
    pool : multiprocessing.Pool or None, optional
        Worker pool for Jacobian columns.
    prepare_passdata : callable or None, optional
        If set, ``prepare_passdata(params, batch)`` replaces each
        batch before the Jacobian (used to freeze sky).
    verbose : bool, optional
        Print per-batch progress. Default is False.

    Returns
    -------
    JtJ : ndarray
        Accumulated Gram matrix.
    Jtr : ndarray
        Accumulated ``J.T @ r``.
    """
    JtJ = None
    Jtr = None
    n_batch = len(batches)
    for i_batch, batch in enumerate(batches):
        if verbose:
            print('  Jacobian batch {0}/{1}'.format(i_batch + 1, n_batch),
                  time.asctime())
        pdata = (prepare_passdata(params, batch)
                 if prepare_passdata is not None else batch)
        A, b, _resid = jacobian_normal_eqns(
            residfn, params, displ_list, pdata, pool=pool)
        if JtJ is None:
            JtJ = A
            Jtr = b
        else:
            JtJ = JtJ + A
            Jtr = Jtr + b
    if JtJ is None:
        raise ValueError('accumulate_normal_eqns requires at least one batch')
    return JtJ, Jtr


def miniLM_accumulated(ministart, miniscale, residfn, batches,
                       full_passdata=None, verbose=False, maxiter=3,
                       maxlam=100000, pool=None, return_Cmat=False,
                       reuse_jacobian=True, prepare_passdata=None,
                       jacobian_cache=None, cache_key=None):
    """Levenberg-Marquardt using batched normal-equation accumulation.

    Same LM accept/reject logic as ``miniLM``, but ``J.T J`` is
    summed over ``batches`` so every residual can enter the fit
    without storing the full dense Jacobian. When the residual is
    linear in the free parameters, ``J.T J`` is reused after the
    first accumulation and ``J.T r`` is updated by ``-J.T J @ delta``.

    Parameters
    ----------
    ministart : array-like
        Starting full parameter vector.
    miniscale : array-like
        Characteristic scales; zeros mark fixed parameters.
    residfn : callable
        Residual ``residfn(P, [passdata])`` (or pooled tuple form).
    batches : list
        Residual batches forwarded as ``passdata``.
    full_passdata : object, optional
        ``passdata`` used for chi-squared evaluations. Default is
        the flattened union of ``batches``.
    verbose : bool, optional
        Print iteration diagnostics. Default is False.
    maxiter : int, optional
        Maximum accepted steps. Default is 3.
    maxlam : float, optional
        Maximum damping parameter. Default is 100000.
    pool : multiprocessing.Pool or None, optional
        Worker pool for Jacobian columns and residual evaluations.
    return_Cmat : bool, optional
        Invert the last ``JtJ`` for a covariance. Default is False.
    reuse_jacobian : bool, optional
        After the first accumulation, update ``Jtr`` instead of
        rebuilding ``J``. Default is True.
    prepare_passdata : callable or None, optional
        Forwarded to :func:`accumulate_normal_eqns`.
    jacobian_cache : dict or None, optional
        If set, store ``JtJ`` / ``Jtr`` after the first accumulation
        and reuse them when ``cache_key`` matches (dithers unchanged
        across outer photometry iterations).
    cache_key : object, optional
        Identity for ``jacobian_cache``. Typically the dither state.

    Returns
    -------
    P : ndarray
        Best-fit full parameter vector.
    F : float
        Best-fit chi-squared.
    Cmat : ndarray or None
        Covariance of free parameters, or None.
    """
    params0 = array(ministart, dtype=float64)
    displ_list = array(miniscale, dtype=float64)
    if full_passdata is None:
        full_passdata = []
        for batch in batches:
            full_passdata.extend(list(batch))

    unpad_params = get_unpad_params(params0, displ_list)
    params = get_pad_params(unpad_params, displ_list, params0)
    curchi2_vec = array(_call_residfn(residfn, params, full_passdata, pool),
                        dtype=float64)
    curchi2 = float(dot(curchi2_vec, curchi2_vec))

    lam = 1.e-6
    lamscale = 2.
    itercount = 0
    was_just_searching = 0
    JtJ = None
    Jtr = None
    if (reuse_jacobian and jacobian_cache is not None
            and cache_key is not None
            and jacobian_cache.get('key') == cache_key
            and jacobian_cache.get('JtJ') is not None):
        JtJ = array(jacobian_cache['JtJ'], dtype=float64, copy=True)
        Jtr = (array(jacobian_cache['Jtr'], dtype=float64)
               - JtJ.dot(unpad_params
                         - array(jacobian_cache['unpad'], dtype=float64)))
        if verbose:
            print('Reusing cached JtJ', time.asctime())

    def _store_cache():
        if (jacobian_cache is not None and cache_key is not None
                and JtJ is not None and Jtr is not None):
            jacobian_cache['key'] = cache_key
            jacobian_cache['JtJ'] = array(JtJ, dtype=float64, copy=True)
            jacobian_cache['Jtr'] = array(Jtr, dtype=float64, copy=True)
            jacobian_cache['unpad'] = array(unpad_params, dtype=float64,
                                            copy=True)

    def _try_step(lam_val):
        JtJ_lam = array(JtJ, dtype=float64, copy=True)
        for i in range(len(JtJ_lam)):
            JtJ_lam[i, i] *= (1. + lam_val)
        delta = -linalg.solve(JtJ_lam, Jtr)
        trial = get_pad_params(unpad_params + delta, displ_list, params0)
        resid = array(_call_residfn(residfn, trial, full_passdata, pool),
                      dtype=float64)
        return delta, trial, resid, float(dot(resid, resid))

    while lam < maxlam and itercount < maxiter:
        itercount += 1
        params = get_pad_params(unpad_params, displ_list, params0)
        if not was_just_searching and (JtJ is None or not reuse_jacobian):
            if verbose:
                print('Accumulating normal equations', time.asctime())
            JtJ, Jtr = accumulate_normal_eqns(
                residfn, params, displ_list, batches, pool=pool,
                prepare_passdata=prepare_passdata, verbose=verbose)
            if verbose:
                print('Done accumulation', time.asctime())
        was_just_searching = 0

        try:
            delta2, trial2, resid2, chi2_2 = _try_step(lam / lamscale)
            delta1, trial1, resid1, chi2_1 = _try_step(lam)
        except linalg.LinAlgError:
            print('Uninvertible accumulated JtJ')
            Cmat = None
            _store_cache()
            return params, curchi2, Cmat

        accepted_delta = None
        if chi2_2 < curchi2:
            curchi2 = chi2_2
            unpad_params = unpad_params + delta2
            accepted_delta = delta2
            lam /= lamscale
        elif chi2_1 < curchi2:
            curchi2 = chi2_1
            unpad_params = unpad_params + delta1
            accepted_delta = delta1
        else:
            itercount -= 1
            was_just_searching = 1
            while chi2_1 >= curchi2 and lam < maxlam:
                if verbose:
                    print('Searching... ', lam)
                lam *= lamscale
                try:
                    delta1, trial1, resid1, chi2_1 = _try_step(lam)
                except linalg.LinAlgError:
                    print('Uninvertible accumulated JtJ')
                    params = get_pad_params(unpad_params, displ_list, params0)
                    _store_cache()
                    return params, curchi2, None

        if (reuse_jacobian and accepted_delta is not None
                and JtJ is not None):
            Jtr = Jtr - JtJ.dot(accepted_delta)

        if verbose:
            print('itercount, lam, curchi2 ', itercount, lam, curchi2)

    params = get_pad_params(unpad_params, displ_list, params0)
    Cmat = None
    if return_Cmat and JtJ is not None:
        try:
            if linalg.det(JtJ) != 0.:
                Cmat = linalg.inv(JtJ)
            else:
                print('Determinant is zero!')
        except linalg.LinAlgError:
            print('Determinant is zero!')
    _store_cache()
    return params, curchi2, Cmat


def miniGN(params, orig_merged_list, displ_list, verbose, pool = None):
    """Gauss-Newton minimization of a residual vector.

    Parameters
    ----------
    params : array-like
        Starting full parameter vector.
    orig_merged_list : list
        ``[residfn, inlimit_placeholder, ...]``; the first two
        entries are stripped.
    displ_list : array-like
        Characteristic scales; zeros mark fixed parameters.
    verbose : bool
        If True, print iteration diagnostics.
    pool : multiprocessing.Pool or None, optional
        Optional worker pool for Jacobian columns.

    Returns
    -------
    result : list
        ``[P, F]`` with ``P`` shape ``(1, npar)`` and ``F`` the
        sum of squared residuals.
    """
    params = array(params, dtype=float64)
    displ_list = array(displ_list, dtype=float64)

    # fix_list -- 1 = fix

    merged_list = copy.deepcopy(orig_merged_list)
    modelfn = orig_merged_list[0]
    del merged_list[0]
    del merged_list[0] #placeholder for inlimit

    lam = 1.
    lamscale = 2.


    maxiter = 150

    converged = 0

    curchi2 = modelfn(params, merged_list)

    unpad_offsetparams = get_unpad_params(array(displ_list, dtype=float64), displ_list)*1.e-6


    unpad_params = get_unpad_params(params, displ_list)
    print("unpad_params ", unpad_params)

    itercount = 0
    while itercount < maxiter:
        itercount += 1


        if verbose:
            print(len(unpad_offsetparams), len(unpad_params), len(displ_list), len(params), len(curchi2))

        Jacob = Jacobian(modelfn, unpad_offsetparams, merged_list, unpad_params, displ_list, params, len(curchi2), use_dense_J, pool = pool)

        if verbose:
            print("Jacob.shape ", Jacob.shape)
        Jacobt = transpose(Jacob)
        print("Dot Start")
        JtJ = dot(Jacobt, Jacob)
        print("Dot Finish")


        chi2_1 = 1.e10
        lam = 1.e-10

        JtJ_lam = copy.deepcopy(JtJ)


        try:
            print("delta1")
            delta1 = -dot(linalg.inv(JtJ_lam), dot(Jacobt, curchi2))
        except:

            print("Uninvertible Matrix!")
            return [
                array([get_pad_params(unpad_params, displ_list, params)],dtype=float64),
                array([chi2fromresid(curchi2, Wmat), -1], dtype=float64)]


        while  sum(chi2_1**2.) >= sum(curchi2**2.):


            unpad_params1 = get_pad_params(unpad_params + delta1*lam, displ_list, params)

            chi2_1 = modelfn(unpad_params1, merged_list)

            if sum(chi2_1**2.) < sum(curchi2**2.):
                curchi2 = chi2_1
                unpad_params = unpad_params + delta1*lam
            else:
                lam /= lamscale
                if verbose:
                    print("lam ", lam)



        if verbose:
            print("itercount, unpad_params, lam, curchi2 ", itercount, unpad_params, lam, sum(curchi2**2.))

    return [
        array([get_pad_params(unpad_params, displ_list, params)],dtype=float64),
              array([sum(curchi2**2.)],dtype=float64)]
