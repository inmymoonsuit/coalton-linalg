;;; The packages of coalton-linalg, as data. A caller uses the public ones and no other.
;;; tests/packages.lisp holds this file to the sources, to the system's version, and to the two
;;; documents that list the public packages for a reader.
(:library "coalton-linalg"
 :version "0.23.1"
 :public ("coalton-linalg/conjugate-gradient"
          "coalton-linalg/dense/indefinite-ldlt"
          "coalton-linalg/dense/jacobi"
          "coalton-linalg/dense/orthogonal"
          "coalton-linalg/errors"
          "coalton-linalg/lsqr"
          "coalton-linalg/numeric"
          "coalton-linalg/refinement"
          "coalton-linalg/sparse/augmented"
          "coalton-linalg/sparse/csc"
          "coalton-linalg/sparse/damped"
          "coalton-linalg/sparse/dependent-rows"
          "coalton-linalg/sparse/gram"
          "coalton-linalg/sparse/lu"
          "coalton-linalg/sparse/rank-deficient"
          "coalton-linalg/sparse/scaling"
          "coalton-linalg/sparse/spd-ldlt")
 :internal ("coalton-linalg/dense/limits"
            "coalton-linalg/internal/float"
            "coalton-linalg/sparse/limits"
            "coalton-linalg/sparse/ordering"))
