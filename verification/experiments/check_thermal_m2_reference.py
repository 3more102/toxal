#!/usr/bin/env python3
"""Independent manufactured thermal oracle; does not run or accept a solver."""
import itertools
import math

BASE = ((3., .35, -.2), (.35, 4., .45), (-.2, .45, 5.))
SLOPE = ((.30, .045, -.025), (.045, .45, .065), (-.025, .065, .52))
CURVATURE = ((1., .15, -.10), (.15, .70, .20), (-.10, .20, .50))
LINEAR = (.4, .3, .2)
T0 = 300.
TIMES = (0., .2, .55, 1.)


def action(matrix, v):
    return tuple(math.fsum(a*b for a, b in zip(row, v)) for row in matrix)


def field(x, time):
    quadratic = action(CURVATURE, x)
    shape = 1. + math.fsum((s+.5*q)*u for s, q, u in zip(LINEAR, quadratic, x))
    amp = 1. + .5*time + .25*time*time
    gradient = tuple(amp*(s+q) for s, q in zip(LINEAR, quadratic))
    return T0 + amp*shape, (.5 + .5*time)*shape, gradient, amp


def material(temp):
    dtemp = temp-T0
    return tuple(tuple(a+dtemp*b for a, b in zip(ar, br))
                 for ar, br in zip(BASE, SLOPE))


def capacity(temp):
    return 2. + .2*(temp-T0)


def stored_energy(temp):
    dtemp = temp-T0
    return 2.*dtemp + .1*dtemp*dtemp


def flux(x, time):
    temp, _, gradient, _ = field(x, time)
    return tuple(-q for q in action(material(temp), gradient))


def source(x, time):
    temp, temp_dt, gradient, amp = field(x, time)
    divergence = amp*math.fsum(a*b for ar, br in zip(material(temp), CURVATURE)
                               for a, b in zip(ar, br))
    divergence += math.fsum(a*b for a, b in zip(gradient, action(SLOPE, gradient)))
    return capacity(temp)*temp_dt-divergence


def outward(x, time, axis, side):
    return (2*side-1)*flux(x, time)[axis]


def robin(x, time, axis, side):
    h = 3. + time + .25*x[(axis+1) % 3]
    return h, field(x, time)[0]-outward(x, time, axis, side)/h


# Three-point Gauss-Legendre, exact through degree 5 in each coordinate.
# The analytic fixture is polynomial (degree <=4 per coordinate for storage).
XW = tuple(((x+1.)*.5, w*.5)
           for x, w in ((-math.sqrt(3/5), 5/9), (0., 8/9),
                        (math.sqrt(3/5), 5/9)))


def integrate(dim, func):
    return math.fsum(math.prod(w for _, w in p)*func(tuple(x for x, _ in p))
                     for p in itertools.product(XW, repeat=dim))


def surface(time, axis, side):
    def surface_integrand(free):
        point = list(free)
        point.insert(axis, float(side))
        return outward(point, time, axis, side)
    return integrate(2, surface_integrand)


def heat_content(time):
    return integrate(3, lambda x: stored_energy(field(x, time)[0]))


def require(err, tolerance, label):
    if not math.isfinite(err) or abs(err) > tolerance:
        raise AssertionError(f"{label}: error={err:.17g}, tolerance={tolerance}")


def main():
    # A strict diagonal-dominance bound holds for K0 and K1 separately.
    # T >= T0 throughout the prescribed range, so their combination is SPD.
    for matrix in BASE, SLOPE:
        assert all(row[i] > sum(abs(row[j]) for j in range(3) if i != j)
                   for i, row in enumerate(matrix))

    dx = 1e-4
    hstep = 1e-4
    strong_error = robin_error = conservation = integrated = 0.
    wrong_sign_error = wrong_storage_error = omitted_tensor_error = 0.
    for t in TIMES:
        total_flux = math.fsum(surface(t, a, b) for a in range(3) for b in range(2))
        rate = integrate(3, lambda x: capacity(field(x, t)[0])*field(x, t)[1])
        volumetric = integrate(3, lambda x: source(x, t))
        conservation = max(conservation, abs(rate + total_flux - volumetric))
        wrong_sign_error = max(wrong_sign_error, abs(rate - total_flux - volumetric))
        wrong_rate = rate + integrate(3, lambda x: .2*field(x, t)[0]*field(x, t)[1])
        wrong_storage_error = max(wrong_storage_error, abs(wrong_rate + total_flux - volumetric))
        for x in ((.21, .43, .67), (.73, .32, .11), (.51, .85, .18)):
            temp, _, grad, amp = field(x, t)
            tensor = material(temp)
            missing = math.fsum(tensor[i][j]*amp*CURVATURE[i][j]
                                + grad[i]*SLOPE[i][j]*grad[j]
                                for i in range(3) for j in range(3) if i != j)
            omitted_tensor_error = max(omitted_tensor_error, abs(missing))
            storage_rate = (stored_energy(field(x, t+hstep)[0])
                            - stored_energy(field(x, t-hstep)[0]))/(2*hstep)
            fd_div = 0.
            for axis in range(3):
                plus, minus = list(x), list(x)
                plus[axis] += dx
                minus[axis] -= dx
                fd_div += (flux(plus, t)[axis]-flux(minus, t)[axis])/(2*dx)
                for side in range(2):
                    face = list(x)
                    face[axis] = float(side)
                    h, ambient = robin(face, t, axis, side)
                    robin_error=max(robin_error, abs(h*(field(face,t)[0]-ambient)
                                                    - outward(face,t,axis,side)))
            strong_error=max(strong_error, abs(storage_rate+fd_div-source(x,t)))

        exchange = t*integrate(1, lambda p: integrate(3, lambda x: source(x,t*p[0]))
                                 - math.fsum(surface(t*p[0],a,b)
                                             for a in range(3) for b in range(2)))
        integrated=max(integrated, abs(heat_content(t)-heat_content(0)-exchange))
    for err, tol, label in ((conservation, 3e-12, "domain conservation"),
                            (strong_error, 1e-6, "independent finite-difference strong form"),
                            (robin_error, 1e-11, "Robin boundary"),
                            (integrated, 3e-12, "integrated heat content")):
        require(err, tol, label)

    if not (wrong_sign_error > 1. and wrong_storage_error > 1. and omitted_tensor_error > .1):
        raise AssertionError("Manufactured case did not discriminate deliberate errors")

    # Separate closed-form enthalpy ODE: solve H(T)=Q*t without integrating dT/dt.
    for t in TIMES:
        q = 6.
        delta = (2*q*t)/(2.+math.sqrt(4.+.4*q*t))
        require(stored_energy(T0+delta)-q*t, 1e-12, "insulated ODE")
    print(f"oracle_only=true strong_form_fd_max={strong_error:.3e} "
          f"instantaneous_conservation_max={conservation:.3e} "
          f"integrated_conservation_max={integrated:.3e} robin_max={robin_error:.3e}")
    print(f"negative_controls wrong_outward_sign={wrong_sign_error:.3e} "
          f"wrong_c_times_t={wrong_storage_error:.3e} diagonal_only={omitted_tensor_error:.3e}")


if __name__ == "__main__":
    main()
