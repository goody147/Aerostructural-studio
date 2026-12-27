/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * spring.hpp - linear spring and damper between two nodes, or between a node and the ground.
 *
 * Node a holds the spring axes Q0 (columns, initial global axes) and the attachment point of node b at the offset
 * r0 = x_b0 - x_a0. Generalized deformations in spring axes, q = [d; phi]:
 *   d = Q0^T (Ca^T (x_b - x_a) - r0),   phi = Q0^T log(Ca^T Cb),
 * with the exact rates
 *   d' = Q0^T Ca^T (x_b' - x_a' - w_a x (x_b - x_a)),   phi' = Q0^T J_l^-1(log(Ca^T Cb)) Ca^T (w_b - w_a),
 * where w = J_l(dthhat) dthhat' is the angular velocity of a node relative to the a frame. With [f; m] = K q + C q',
 *   F = Ca Q0 f,   M = Ca J_l^-T(log(Ca^T Cb)) Q0 m,
 * the node balance gains +F, +M at node b and -F, -M - (x_b - x_a) x F at node a. These are the derivatives of the
 * potential q^T K q / 2 (and of the Rayleigh function q'^T C q' / 2) with respect to the node displacements and
 * spatial virtual rotations, so the spring is conservative for any relative rotation below pi.
 *
 * A ground spring (no node a) has Ca = I and x_a = x_b0 - r0. Stationary option (ground springs only): the
 * translational damping acts on the inertial velocity of node b, x_b' + va + wa x x_b, as for a damper fixed in an
 * inertial frame while the a frame turns. The model then stays time-invariant only if the ground point lies on the
 * axis of wa, va = 0, and the translational stiffness and damping are isotropic about that axis (an isotropic bearing
 * of a shaft analysed in a frame that spins with it).
 *
 * Free-rotation option: the relative rotation of the nodes about spring axis 1 is free and never evaluated. This is
 * a radial bearing on a shaft that spins in the analysis frame, whose relative rotation passes pi within half a turn.
 * q = [d; 0; phi2; phi3] holds the translations as above and the tilt of the axis of node b relative to node a,
 *   t = Q0^T Ca^T a_b,   a_b = Cb Q0 e1,   phi2 = -t3,   phi3 = t2,
 * which are the rotations about spring axes 2 and 3 to first order. Their rates are those of
 * t' = Q0^T Ca^T ((w_b - w_a) x a_b). With [f; m] = K q + C q' and g = [0; m3; -m2], the moment a_b x (Ca Q0 g) is
 * added at node b and subtracted at node a: the derivative of the potential and of the Rayleigh function with respect
 * to the spatial virtual rotations. K and C have no entries for the rotation about axis 1. Without entries for the
 * tilt (Spring::tilt false) the spring acts on the translations only.
 *
 * Law: a local force law in the plane of spring axes 2 and 3 (elem/bearing_law.hpp), with node b as the journal and
 * node a as the housing. The force of the law on the journal, a function of (d2, d3) and their rates, acts beside
 * that of K and C. The friction force of a contact acts at the surface of the journal, at the distance r_surface from
 * the axis of node b: its surface speed holds the relative angular velocity about spring axis 1 times r_surface, and
 * its moment about that axis acts on node b and the opposite on node a.
 *
 * Local unknowns z (12): [uhat_a, dthhat_a, uhat_b, dthhat_b]; rows: [force_a, moment_a, force_b, moment_b].
 */
#pragma once

#include "elem/bearing_law.hpp"
#include "elem/geb_beam.hpp"

namespace rd {

struct Spring {
    int na = -1, nb = -1;                              // na < 0: ground
    Eigen::Matrix3d Q0 = Eigen::Matrix3d::Identity();  // spring axes (columns), initial global axes
    Eigen::Vector3d r0 = Eigen::Vector3d::Zero();      // initial offset of node b from node a
    Mat6 K = Mat6::Zero(), C = Mat6::Zero();           // stiffness and damping in spring axes
    bool stationary = false;
    bool free_rotation = false;                        // relative rotation about axis 1 free
    bool tilt = false;                                 // free rotation with entries of K or C for the tilt
    int law = 0;                                       // blaw::Kind of the law; 0: none
    double lawp[blaw::kNpar] = {};                     // parameters of the law
    bool friction() const { return law == blaw::CONTACT && lawp[7] != 0.0; }
};

// number of output values of a spring (aux below): generalized forces of K, C and the law in spring axes, which are
// the force and moment of the spring on node a (6); force of the law on node b along axes 2 and 3; normal force and
// friction force of its contact; eccentricity of the law (its ratio to the clearance, or the distance without one)
const int kSpringAux = 11;

// subtracts the force of the law on node b from the generalized forces f and returns the friction force of its
// contact; om is the relative angular velocity about spring axis 1
template <class T>
T spring_law(const Spring& s, const V3<T>& d, const V3<T>& dd, const T& om, V3<T>& f, T* aux)
{
    T fy, fz, fn, ft;
    blaw::force<T>(s.law, s.lawp, d(1), d(2), dd(1), dd(2), om, fy, fz, fn, &ft);
    f(1) -= fy;
    f(2) -= fz;
    if (aux) {
        const T ey = d(1) - s.lawp[0], ez = d(2) - s.lawp[1];
        const T e = blaw::root(T(ey * ey + ez * ez));
        aux[6] = fy;
        aux[7] = fz;
        aux[8] = fn;
        aux[9] = ft;
        aux[10] = s.lawp[2] > 0.0 ? T(e / s.lawp[2]) : e;
    }
    return ft;
}

// residual of a spring with free relative rotation (Spring::free_rotation): the translational part of
// spring_residual with the same velocity terms and, with Spring::tilt, the tilt of the axis of node b
template <class T>
void spring_translation_residual(const Spring& s, const Eigen::Vector3d& xa0, const Eigen::Vector3d& xb0,
                                 const Eigen::Matrix3d& Crefa, const Eigen::Matrix3d& Crefb,
                                 const Eigen::Vector3d& va, const Eigen::Vector3d& wa, const T* z, const T* zd, T* out,
                                 T* q, T* aux)
{
    typedef V3<T> V;
    typedef M3<T> M;
    const V ua = geb_v3(z), tha = geb_v3(z + 3), ub = geb_v3(z + 6);
    const V uad = geb_v3(zd), thad = geb_v3(zd + 3), ubd = geb_v3(zd + 6);
    const M Ca = rotmat(tha) * Crefa.cast<T>();
    const M Q0 = s.Q0.cast<T>();
    const V rab = (xb0 - xa0).cast<T>() + ub - ua;
    const V wan = jac_left(tha) * thad;
    V vrel = ubd - uad - wan.cross(rab);
    if (s.stationary) vrel = ubd + va.cast<T>() + wa.cast<T>().cross(xb0.cast<T>() + ub);
    const V d = Q0.transpose() * (Ca.transpose() * rab - s.r0.cast<T>());
    const V dd = Q0.transpose() * (Ca.transpose() * vrel);
    V f = s.K.topLeftCorner<3, 3>().cast<T>() * d + s.C.topLeftCorner<3, 3>().cast<T>() * dd;
    V ph = V::Zero(), mq = V::Zero(), mb = V::Zero();  // tilt angles, their moments, residual moment at node b
    const bool turning = s.tilt || s.friction();
    V wrel = V::Zero();
    if (turning) {
        const V thb = geb_v3(z + 9), thbd = geb_v3(zd + 9);
        wrel = jac_left(thb) * thbd - wan;
        if (s.tilt) {
            const V ab = rotmat(thb) * (Crefb.cast<T>() * Q0.col(0));
            const V t = Q0.transpose() * (Ca.transpose() * ab);
            const V td = Q0.transpose() * (Ca.transpose() * wrel.cross(ab));
            V phd, g;
            ph << T(0.0), -t(2), t(1);
            phd << T(0.0), -td(2), td(1);
            f += s.K.topRightCorner<3, 3>().cast<T>() * ph + s.C.topRightCorner<3, 3>().cast<T>() * phd;
            mq = s.K.bottomLeftCorner<3, 3>().cast<T>() * d + s.C.bottomLeftCorner<3, 3>().cast<T>() * dd +
                 s.K.bottomRightCorner<3, 3>().cast<T>() * ph + s.C.bottomRightCorner<3, 3>().cast<T>() * phd;
            g << T(0.0), mq(2), -mq(1);
            mb = ab.cross(V(Ca * (Q0 * g)));
        }
    }
    if (s.law) {
        const T om = s.friction() ? T(V(Q0.transpose() * (Ca.transpose() * wrel))(0)) : T(0.0);
        const T ft = spring_law<T>(s, d, dd, om, f, aux);
        if (s.friction()) mb -= (s.lawp[8] * ft) * V(Ca * Q0.col(0));
    }
    const V F = Ca * (Q0 * f);
    const V fa = -F;
    V ma = -rab.cross(F);
    if (turning) ma -= mb;
    for (int i = 0; i < 3; ++i) {
        out[i] = fa(i);
        out[3 + i] = ma(i);
        out[6 + i] = F(i);
        out[9 + i] = mb(i);
    }
    if (q)
        for (int i = 0; i < 3; ++i) {
            q[i] = d(i);
            q[3 + i] = ph(i);
        }
    if (aux)
        for (int i = 0; i < 3; ++i) {
            aux[i] = f(i);
            aux[3 + i] = mq(i);
        }
}

// residual rows (12) and, if q is given, the deformations q (6); xa0 is the initial position of node a (ground:
// x_b0 - r0). aux, if given, receives the kSpringAux output values (those of the law are zero without a law).
template <class T>
void spring_residual(const Spring& s, const Eigen::Vector3d& xa0, const Eigen::Vector3d& xb0,
                     const Eigen::Matrix3d& Crefa, const Eigen::Matrix3d& Crefb, const Eigen::Vector3d& va,
                     const Eigen::Vector3d& wa, const T* z, const T* zd, T* out, T* q = nullptr, T* aux = nullptr)
{
    typedef V3<T> V;
    typedef M3<T> M;
    typedef Eigen::Matrix<T, 6, 1> V6;
    if (aux)
        for (int i = 0; i < kSpringAux; ++i) aux[i] = T(0.0);
    if (s.free_rotation) {
        spring_translation_residual<T>(s, xa0, xb0, Crefa, Crefb, va, wa, z, zd, out, q, aux);
        return;
    }
    const V ua = geb_v3(z), tha = geb_v3(z + 3), ub = geb_v3(z + 6), thb = geb_v3(z + 9);
    const V uad = geb_v3(zd), thad = geb_v3(zd + 3), ubd = geb_v3(zd + 6), thbd = geb_v3(zd + 9);
    const M Ca = rotmat(tha) * Crefa.cast<T>(), Cb = rotmat(thb) * Crefb.cast<T>();
    const M Q0 = s.Q0.cast<T>();
    const V rab = (xb0 - xa0).cast<T>() + ub - ua;
    const V phi = logmap(M(Ca.transpose() * Cb));
    const V wan = jac_left(tha) * thad, wbn = jac_left(thb) * thbd;
    V vrel = ubd - uad - wan.cross(rab);
    if (s.stationary) vrel = ubd + va.cast<T>() + wa.cast<T>().cross(xb0.cast<T>() + ub);
    const M Jli = jac_left_inv(phi);
    V6 qv, qd;
    qv << Q0.transpose() * (Ca.transpose() * rab - s.r0.cast<T>()), Q0.transpose() * phi;
    qd << Q0.transpose() * (Ca.transpose() * vrel), Q0.transpose() * (Jli * (Ca.transpose() * (wbn - wan)));
    V6 fq = s.K.cast<T>() * qv + s.C.cast<T>() * qd;
    T ft = T(0.0);
    if (s.law) {
        const T om = s.friction() ? T(V(Q0.transpose() * (Ca.transpose() * (wbn - wan)))(0)) : T(0.0);
        V f3 = fq.template head<3>();
        ft = spring_law<T>(s, V(qv.template head<3>()), V(qd.template head<3>()), om, f3, aux);
        fq.template head<3>() = f3;
    }
    const V F = Ca * (Q0 * fq.template head<3>());
    V Mo = Ca * (Jli.transpose() * (Q0 * fq.template tail<3>()));
    if (s.friction()) Mo -= (s.lawp[8] * ft) * V(Ca * Q0.col(0));
    const V fa = -F, ma = -Mo - rab.cross(F);
    const V* blocks[4] = {&fa, &ma, &F, &Mo};
    for (int k = 0; k < 4; ++k)
        for (int i = 0; i < 3; ++i) out[3 * k + i] = (*blocks[k])(i);
    if (q)
        for (int i = 0; i < 6; ++i) q[i] = qv(i);
    if (aux)
        for (int i = 0; i < 6; ++i) aux[i] = fq(i);
}

}  // namespace rd
