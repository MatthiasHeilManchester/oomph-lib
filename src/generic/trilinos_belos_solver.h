// LIC// ====================================================================
// LIC// This file forms part of oomph-lib, the object-oriented,
// LIC// multi-physics finite-element library, available
// LIC// at http://www.oomph-lib.org.
// LIC//
// LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
// LIC//
// LIC// This library is free software; you can redistribute it and/or
// LIC// modify it under the terms of the GNU Lesser General Public
// LIC// License as published by the Free Software Foundation; either
// LIC// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
// LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// LIC// Lesser General Public License for more details.
// LIC//
// LIC// You should have received a copy of the GNU Lesser General Public
// LIC// License along with this library; if not, write to the Free Software
// LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
// LIC// 02110-1301  USA.
// LIC//
// LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
// LIC//
// LIC//====================================================================

#ifndef OOMPH_TRILINOS_BELOS_SOLVER_HEADER
#define OOMPH_TRILINOS_BELOS_SOLVER_HEADER

#include "iterative_linear_solver.h"

namespace oomph
{
  //===========================================================================
  /// Krylov solver using the Trilinos Tpetra and Belos packages.
  ///
  /// The available algorithms are GMRES, CG and BiCGStab. GMRES and
  /// BiCGStab use right preconditioning, whereas CG uses the left-
  /// preconditioned formulation required by Belos' CG iteration. CG is only
  /// appropriate for a symmetric positive-definite system with a compatible
  /// preconditioner. The caller is responsible for ensuring that these
  /// mathematical restrictions are satisfied.
  ///
  /// The selected algorithm is changed through solver_type(). The inherited
  /// tolerance(), max_iter(), preconditioner_pt() and
  /// Setup_preconditioner_before_solve controls apply to all three
  /// algorithms. GMRES additionally uses its existing unrestarted basis
  /// configuration; CG and BiCGStab do not receive GMRES-specific
  /// parameters. Belos' return status determines converged(), while
  /// iterations(), maximum_iterations_reached(), breakdown_detected() and
  /// achieved_residual() report the corresponding solve diagnostics. The
  /// achieved residual is explicitly calculated after the Belos solve and is
  /// separate from the Belos convergence status; it therefore does not
  /// replace independent accuracy checks. When an error is requested, the
  /// Belos return status is included in the established oomph-lib
  /// convergence-failure message.
  //===========================================================================
  class TrilinosBelosSolver : public IterativeLinearSolver
  {
  public:
    /// The solver types currently supported by this class.
    enum Belos_solver_types
    {
      GMRES,
      CG,
      BiCGStab
    };

    /// Constructor
    TrilinosBelosSolver();

    /// Destructor
    ~TrilinosBelosSolver() override;

    /// Broken copy constructor
    TrilinosBelosSolver(const TrilinosBelosSolver&) = delete;

    /// Broken assignment operator
    void operator=(const TrilinosBelosSolver&) = delete;

    /// Solve the linear system assembled from the problem.
    void solve(Problem* const& problem_pt, DoubleVector& result) override;

    /// Solve the linear system specified by a CRDoubleMatrix and RHS.
    void solve(DoubleMatrixBase* const& matrix_pt,
               const DoubleVector& rhs,
               DoubleVector& result) override;

    /// Resolve is deliberately unsupported because this implementation does
    /// not retain a matrix or preconditioner state between solves. A future
    /// implementation should reuse both states, avoid repeating
    /// preconditioner setup, preserve the native iterative-solver lifecycle,
    /// and bypass setup regardless of Setup_preconditioner_before_solve.
    void resolve(const DoubleVector& rhs, DoubleVector& result) override;

    /// Number of iterations taken by the most recent solve attempt.
    unsigned iterations() const override
    {
      return Iterations;
    }

    /// Explicitly calculated relative residual ||A x - b|| / ||b|| from the
    /// most recent solve. This is a diagnostic separate from Belos' return
    /// status.
    double achieved_residual() const
    {
      return Achieved_residual;
    }

    /// Whether Belos reported convergence for the most recent solve.
    bool converged() const
    {
      return Converged;
    }

    /// Whether Belos stopped the most recent solve at its iteration limit.
    bool maximum_iterations_reached() const
    {
      return Maximum_iterations_reached;
    }

    /// Whether Belos detected an algorithmic breakdown in the most recent
    /// solve.
    bool breakdown_detected() const
    {
      return Breakdown_detected;
    }

    /// Access function to the selected Belos solver type (classified by enum).
    unsigned& solver_type()
    {
      return Solver_type;
    }

  private:
    /// Stores the selected solver type (according to enum)
    unsigned Solver_type;

    /// Stores the number of iterations used by the last solve attempt.
    unsigned Iterations;

    /// Stores the explicitly computed relative (or absolute,
    /// if the rhs is zero) residual
    double Achieved_residual;

    /// Indicates whether the last solve converged.
    bool Converged;

    /// Indicates whether Belos returned MaxItersReached for the last solve.
    bool Maximum_iterations_reached;

    /// Indicates whether Belos returned BreakdownDetected for the last solve.
    bool Breakdown_detected;
  };
} // namespace oomph

#endif
