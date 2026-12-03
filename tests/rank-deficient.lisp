(in-package #:coalton-linalg/tests)

;;; Kept rows, their vectors kept from call to call, and the certificate. Every statement is
;;; checked against exact rational arithmetic on the stored doubles: a bound against the exact
;;; norm of the exact product, a certificate against the exact inertia of the kept rows' Gram
;;; matrix less the square of what it claims.

(eval-when (:compile-toplevel :load-toplevel :execute)
  (sb-ext:add-package-local-nickname "RD" "COALTON-LINALG/SPARSE/RANK-DEFICIENT")
  (sb-ext:add-package-local-nickname "RD-CALLER" "COALTON-LINALG/TESTS/RANK-DEFICIENT-CALLERS"))

(defun rd-redundant-entries (state bases columns extras)
  "The stored entries of a matrix of small integers: BASES seeded rows, and EXTRAS rows each a combination of one
or two of them with small integer weights, the rows then shuffled. Returns the entries and the row count."
  (let ((rows '()))
    (dotimes (b bases)
      (let ((row (make-array columns :initial-element 0)))
        (dotimes (j columns)
          (when (< (random 100 state) 60)
            (setf (aref row j) (let ((v (- (random 7 state) 3))) (if (zerop v) 2 v)))))
        (when (every #'zerop row) (setf (aref row (random columns state)) 1))
        (push row rows)))
    (let ((base (coerce (reverse rows) 'vector)))
      (dotimes (e extras)
        (let ((row (make-array columns :initial-element 0)))
          (dotimes (term (1+ (random 2 state)))
            (let ((weight (nth (random 4 state) '(-2 -1 1 2))) (source (aref base (random bases state))))
              (dotimes (j columns) (incf (aref row j) (* weight (aref source j))))))
          (when (every #'zerop row) (replace row (aref base (random bases state))))
          (push row rows))))
    (let ((all (coerce rows 'vector)))
      (loop :for i :from (1- (length all)) :downto 1
            :do (rotatef (aref all i) (aref all (random (1+ i) state))))
      (values (loop :for i :from 0 :for row :across all
                    :append (loop :for j :below columns :unless (zerop (aref row j)) :collect (list i j (aref row j))))
              (length all)))))

(defun rd-vector (kept position m)
  "The kept vector at a position as a dense vector: 1 at its own row, its values at kept rows."
  (let ((v (zeros m)) (start (rd:multiplier-start kept position)) (rows (rd:multiplier-rows kept))
        (values (rd:multiplier-values kept)))
    (setf (aref v (aref (rd:left-out-rows kept) position)) 1d0)
    (dotimes (e (rd:multiplier-count kept position) v)
      (setf (aref v (aref rows (+ start e))) (aref values (+ start e))))))

(defun rd-check-bounds (label kept matrix a m)
  "Every standing bound holds for the exact product with the vector as kept, is no looser than the product bound
over the whole matrix, and the gap bound holds for their sum. Returns the sum of the exact squares."
  (let ((total 0))
    (dotimes (p (rd:left-out-count kept))
      (let* ((v (rd-vector kept p m)) (exact (dr-product-squared a v)) (bound (rd:residual-bound kept p)))
        (incf total exact)
        (assert (and (plusp bound) (<= exact (expt (rational bound) 2))) ()
                "~A, row ~D: the product's norm is ~E and its bound ~E." label p (sqrt (float exact 1d0)) bound)
        (let ((whole (rows:transpose-product-bound matrix v)))
          (assert (<= bound (* whole (+ 1d0 1d-12))) ()
                  "~A, row ~D: the bound over the rows touched, ~E, exceeds the one over the whole matrix, ~E." label p
                  bound whole))))
    (let ((gap (rd:gap-bound kept)))
      (assert (<= total (expt (rational gap) 2)) () "~A: the gap bound ~E is below the root of the sum, ~E." label gap
              (sqrt (float total 1d0))))
    total))

(defun rd-kept-rows (kept m)
  (let ((out (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list)))
    (loop :for i :below m :unless (member i out) :collect i)))

(defun rd-proved-p (a kept m bound)
  "Whether every singular value of the kept rows exceeds BOUND, exactly: their Gram matrix less its square is
positive definite."
  (let* ((kept-rows (rd-kept-rows kept m)) (r (length kept-rows)))
    (multiple-value-bind (positive negative zero) (exact-inertia (dr-gram-shifted (dr-rows a kept-rows) (expt (rational bound) 2)))
      (declare (ignore negative zero))
      (= positive r))))

(defun run-rank-deficient-exact-tests ()
  (let ((state (sb-ext:seed-random-state 20261123)) (cases 0) (vectors 0) (certified 0) (refused 0) (kinds (list 0 0 0 0 0 0)))
    (loop :for (bases columns extras) :in '((2 4 1) (3 5 2) (4 6 3) (5 5 4) (6 9 5) (4 4 2) (7 10 6))
          :do (dotimes (repeat 6)
                (multiple-value-bind (entries m) (rd-redundant-entries state bases columns extras)
                  (let* ((label (format nil "~D+~D rows by ~D #~D" bases extras columns repeat))
                         (matrix (csc-from-entries m columns entries)) (a (dr-dense m columns entries))
                         (kept (rd:analyze matrix)) (rank (dr-rank a)))
                    (incf cases)
                    (assert (not (rd:kept-found? kept)))
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)) () "~A: the search gave ~D." label
                            (rd-caller:find-code kept matrix 1d-6 1d-12))
                    (assert (and (rd:kept-found? kept) (= rank (rd:kept-count kept))
                                 (= (- m rank) (rd:left-out-count kept)))
                            () "~A: kept ~D rows of exact rank ~D." label (rd:kept-count kept) rank)
                    (incf vectors (rd:left-out-count kept))
                    (rd-check-bounds label kept matrix a m)
                    ;; The combinations are the exact ones to rounding: the gap is tiny beside the matrix.
                    (assert (<= (rd:gap-bound kept) 1d-10) () "~A: the gap bound is ~E." label (rd:gap-bound kept))
                    ;; A vector cut harder is another vector, and its bound is still a bound.
                    (let ((before (loop :for p :below (rd:left-out-count kept) :sum (rd:multiplier-count kept p))))
                      (dolist (drop '(1d-3 0.5d0 0.99d0))
                        (assert (= 0 (rd-caller:find-code kept matrix 1d-6 drop)))
                        (assert (<= (loop :for p :below (rd:left-out-count kept) :sum (rd:multiplier-count kept p)) before))
                        (rd-check-bounds (format nil "~A, drop ~S" label drop) kept matrix a m)))
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    ;; The certificate, over a ladder of floors: what it issues is true exactly, and
                    ;; below the bound it proves first it is always issued.
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)) () "~A: no certificate at 1e-9: ~D." label
                            (rd-caller:certify-code kept 1d-9 1d-9))
                    (let ((first (rd:proved-lower-bound kept)))
                      (assert (and (rd:certified? kept) (>= first 1d-9) (rd-proved-p a kept m first)) ()
                              "~A: the bound proved, ~E, is not true of the kept rows." label first)
                      (loop :for power :from -9 :to 3
                            :do (let* ((floor (expt 10d0 power)) (code (rd-caller:certify-code kept 1d-9 floor)))
                                  (incf (nth code kinds))
                                  (cond
                                    ((= code 0)
                                     (incf certified)
                                     (assert (and (>= (rd:proved-lower-bound kept) floor)
                                                  (rd-proved-p a kept m (rd:proved-lower-bound kept)))
                                             () "~A: certified at ~E with ~E, which is false." label floor
                                             (rd:proved-lower-bound kept)))
                                    (t
                                     (incf refused)
                                     (assert (member code '(2 3)) () "~A at ~E: refusal ~D." label floor code)
                                     (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept))))
                                     (assert (> floor (* 0.2d0 first)) ()
                                             "~A: refused at ~E, though ~E was proved before." label floor first))))))
                    ;; A lower floor the gap bound does not come under.
                    (when (plusp (rd:left-out-count kept))
                      (assert (= 1 (rd-caller:certify-code kept (* 0.5d0 (rd:gap-bound kept)) 1d-9))))))))
    (assert (and (> certified 100) (> refused 100)) () "The floors were ~D certified and ~D refused." certified refused)
    (format t "RANK-DEFICIENT-EXACT-PASS cases=~D vectors=~D certified=~D refused=~D by-status=~S~%" cases vectors certified
            refused kinds)))

(defun run-rank-deficient-reprove-tests ()
  "Bounds proved again for other values are bounds for those values and those vectors, whatever the values are."
  (let ((state (sb-ext:seed-random-state 99)) (cases 0) (outdated 0))
    (loop :for (bases columns extras) :in '((3 5 2) (5 7 4) (6 6 3))
          :do (dotimes (repeat 5)
                (multiple-value-bind (entries m) (rd-redundant-entries state bases columns extras)
                  (let* ((matrix (csc-from-entries m columns entries)) (a (dr-dense m columns entries))
                         (kept (rd:analyze matrix)))
                    (assert (= 1 (rd-caller:reprove-code kept matrix)))
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    (let ((bounds (loop :for p :below (rd:left-out-count kept) :collect (rd:residual-bound kept p)))
                          (gap (rd:gap-bound kept)) (starts (loop :for p :to (rd:left-out-count kept) :collect (rd:multiplier-start kept p)))
                          (values (copy-seq (rd:multiplier-values kept))))
                      ;; The same values: the same bounds, bit for bit, and the vectors untouched.
                      (assert (= 0 (rd-caller:reprove-code kept matrix)))
                      (assert (and (equal bounds (loop :for p :below (rd:left-out-count kept) :collect (rd:residual-bound kept p)))
                                   (= gap (rd:gap-bound kept))))
                      ;; Every value moved by a part in a million: the vectors are no longer the
                      ;; combinations, the bounds say by how much, and they hold exactly.
                      (let* ((moved (mapcar (lambda (entry)
                                              (list (first entry) (second entry)
                                                    (* (third entry) (+ 1d0 (* 1d-6 (- (random 2d0 state) 1d0))))))
                                            entries))
                             (other (csc-from-entries m columns moved)) (b (dr-dense m columns moved)))
                        (incf cases)
                        (assert (= 0 (rd-caller:reprove-code kept other)))
                        (assert (equal starts (loop :for p :to (rd:left-out-count kept) :collect (rd:multiplier-start kept p))))
                        (assert (same-bits-p values (rd:multiplier-values kept)) () "A reproof changed a vector.")
                        (rd-check-bounds "moved values" kept other b m)
                        (when (plusp (rd:left-out-count kept))
                          ;; Out of date on purpose: the certificate that held is refused on the gap.
                          (assert (> (rd:gap-bound kept) (* 1d3 gap)))
                          (assert (= 1 (rd-caller:certify-code kept 1d-9 1d-9)) () "Vectors a part in a million out of date were certified at 1e-9.")
                          (incf outdated)
                          ;; And at a floor above what they now leave, the certificate is issued and true.
                          (let ((floor (* 4d0 (rd:gap-bound kept))))
                            (when (= 0 (rd-caller:certify-code kept floor floor))
                              (assert (rd-proved-p b kept m (rd:proved-lower-bound kept))))))
                        ;; Back to the first values: the first bounds.
                        (assert (= 0 (rd-caller:reprove-code kept matrix)))
                        (assert (= gap (rd:gap-bound kept)))
                        (rd-check-bounds "first values again" kept matrix a m)))))))
    (format t "RANK-DEFICIENT-REPROVE-PASS cases=~D out-of-date-refused=~D~%" cases outdated)))

(defun run-rank-deficient-scale-tests ()
  "The same matrix at another scale gives the same rows, the same vectors bit for bit, and bounds and a proved
lower bound that are the first ones times the scale."
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (m 5) (n 3) (cases 0))
    (flet ((at (power)
             (let* ((matrix (csc-from-entries m n (mapcar (lambda (entry)
                                                            (list (first entry) (second entry)
                                                                  (scale-float (coerce (third entry) 'double-float) power)))
                                                          entries)))
                    (kept (rd:analyze matrix)) (floor (scale-float 1d-6 power)))
               (assert (= 0 (rd-caller:find-code kept matrix floor 1d-12)) () "At 2^~D the search gave ~D." power
                       (rd-caller:find-code kept matrix floor 1d-12))
               (assert (= 0 (rd-caller:certify-code kept floor floor)) () "At 2^~D the certificate gave ~D." power
                       (rd-caller:certify-code kept floor floor))
               (list (rd:left-out-count kept) (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept))
                     (copy-seq (rd:multiplier-rows kept)) (copy-seq (rd:multiplier-values kept))
                     (loop :for p :below (rd:left-out-count kept) :collect (rd:residual-bound kept p))
                     (rd:gap-bound kept) (rd:proved-lower-bound kept)))))
      (let ((reference (at 0)))
        (assert (= 2 (first reference)))
        (dolist (power '(-900 -600 -100 100 600 900))
          (let ((scaled (at power)))
            (incf cases)
            (assert (and (equalp (subseq reference 0 3) (subseq scaled 0 3)) (same-bits-p (fourth reference) (fourth scaled)))
                    () "At 2^~D the rows or the vectors differ." power)
            (assert (and (equal (mapcar (lambda (b) (scale-float b power)) (fifth reference)) (fifth scaled))
                         (= (scale-float (sixth reference) power) (sixth scaled))
                         (= (scale-float (seventh reference) power) (seventh scaled)))
                    () "At 2^~D the bounds are ~S, ~S and ~S; scaled from scale 1 they are ~S, ~S and ~S." power
                    (fifth scaled) (sixth scaled) (seventh scaled)
                    (mapcar (lambda (b) (scale-float b power)) (fifth reference)) (scale-float (sixth reference) power)
                    (scale-float (seventh reference) power))))))
    (format t "RANK-DEFICIENT-SCALE-PASS cases=~D~%" cases)))

(defun run-singular-bounds-tests ()
  "The two bounds on the largest singular value hold exactly: the square of the upper less J^T J has no negative
eigenvalue, and J^T J less the square of the lower has one that is not negative."
  (let ((state (sb-ext:seed-random-state 5)) (cases 0) (widest 0d0))
    (loop :for (m n) :in '((1 1) (2 3) (4 4) (5 3) (6 8) (9 9))
          :do (dotimes (repeat 6)
                (let* ((entries (seeded-entries state m n 55 :hub t)) (matrix (csc-from-entries m n entries))
                       (a (dr-dense m n entries)) (out (zeros 2))
                       (gram (build-matrix n (lambda (p q) (loop :for i :below m :sum (* (aref a i p) (aref a i q)))))))
                  (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros n) (zeros m) out)))
                  (let ((lower (aref out 0)) (upper (aref out 1)))
                    (incf cases)
                    (assert (and (plusp lower) (<= lower upper)) () "The bounds are ~S and ~S." lower upper)
                    (setf widest (max widest (/ upper lower)))
                    (multiple-value-bind (positive negative zero)
                        (exact-inertia (build-matrix n (lambda (p q) (- (if (= p q) (expt (rational upper) 2) 0) (aref gram p q)))))
                      (declare (ignore positive zero))
                      (assert (= 0 negative) () "~D by ~D: the upper bound ~S is below the largest singular value." m n upper))
                    (multiple-value-bind (positive negative zero)
                        (exact-inertia (build-matrix n (lambda (p q) (- (aref gram p q) (if (= p q) (expt (rational lower) 2) 0)))))
                      (declare (ignore negative))
                      (assert (plusp (+ positive zero)) () "~D by ~D: the lower bound ~S is above the largest singular value." m n
                              lower))))))
    ;; No step at all still gives two bounds; a matrix of zeros gives a lower bound of zero.
    (let ((out (zeros 2)) (matrix (csc-from-entries 2 2 '((0 0 3) (1 1 4)))))
      (assert (= 0 (rd-caller:bounds-code matrix 0 (zeros 2) (zeros 2) out)))
      (assert (<= (aref out 0) 4d0 (aref out 1)))
      (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros 2) (zeros 2) out)))
      (assert (<= (* 4d0 (- 1d0 1d-9)) (aref out 0) 4d0 (aref out 1)) () "A diagonal matrix's bounds are ~S." out)
      (assert (= 0 (rd-caller:bounds-code (csc-from-entries 2 2 '((0 0 0))) 5 (zeros 2) (zeros 2) out)))
      (assert (and (= 0d0 (aref out 0)) (<= 0d0 (aref out 1) 1d-300)))
      ;; Rows whose entries sum to zero send the vector of ones to zero, and the power method
      ;; started there proved nothing: until 0.22.3 the lower bound here was 0. Two equal
      ;; rows (-a, 0, a, 0) with the zeros stored have sigma_1 = 2 a exactly. With no step the
      ;; bound is the longest row's length, a root two; one step reaches sigma_1, the rank being one.
      (let* ((a 1d-3) (rows (csc-from-entries 2 4 `((0 0 ,(- a)) (0 1 0) (0 2 ,a) (0 3 0)
                                                    (1 0 ,(- a)) (1 1 0) (1 2 ,a) (1 3 0))))
             (exact (* 4 (expt (rational a) 2))))
        (dolist (steps '(0 1 30))
          (assert (= 0 (rd-caller:bounds-code rows steps (zeros 4) (zeros 2) out)))
          (assert (and (<= (expt (rational (aref out 0)) 2) exact)
                       (>= (aref out 0) (* (if (= steps 0) (sqrt 2d0) 2) a (- 1d0 1d-12))))
                  () "Rows that sum to zero, ~D steps: the lower bound is ~S and sigma_1 is ~S." steps (aref out 0) (* 2 a))
          (assert (>= (expt (rational (aref out 1)) 2) exact) () "Its upper bound ~S is below sigma_1." (aref out 1))))
      ;; The longest column on its own. With no step the quotient from the longest row, (9/10, 1/2),
      ;; is 1.5615...; the first column is longer, (1 + 81/100 + 81/100)^(1/2) = 1.6186..., and the
      ;; bound is at least that. Both are below sigma_1, held exactly.
      (let* ((tall (csc-from-entries 3 2 '((0 0 1) (1 0 9/10) (2 0 9/10) (2 1 1/2))))
             (a (dr-dense 3 2 '((0 0 1) (1 0 9/10) (2 0 9/10) (2 1 1/2))))
             (column (sqrt (+ 1d0 (* 2 (expt 0.9d0 2))))))
        (assert (= 0 (rd-caller:bounds-code tall 0 (zeros 2) (zeros 3) out)))
        (assert (>= (aref out 0) (* column (- 1d0 1d-12))) ()
                "With no step the lower bound ~S is below the longest column, ~S." (aref out 0) column)
        (multiple-value-bind (positive negative zero)
            (exact-inertia (build-matrix 2 (lambda (p q) (- (loop :for i :below 3 :sum (* (rational (aref a i p)) (rational (aref a i q))))
                                                           (if (= p q) (expt (rational (aref out 0)) 2) 0)))))
          (declare (ignore negative))
          (assert (plusp (+ positive zero)) () "The lower bound ~S is above the largest singular value." (aref out 0))))
      ;; A longest row that is itself the right singular vector of the smaller singular value: rows
      ;; (3, 3), (5/2, -5/2) and (5/2, -5/2). Along (1, 1) the squared singular value is 18, along
      ;; (1, -1) it is 25, so sigma_1 = 5, and the longest row is (3, 3), of length root 18. Started
      ;; from that row alone the method never leaves it and the bound stays at root 18.
      (let* ((stuck (csc-from-entries 3 2 '((0 0 3) (0 1 3) (1 0 5/2) (1 1 -5/2) (2 0 5/2) (2 1 -5/2))))
             (sigma 5d0))
        (assert (= 0 (rd-caller:bounds-code stuck 30 (zeros 2) (zeros 3) out)))
        (assert (<= (* sigma (- 1d0 1d-6)) (aref out 0) sigma) ()
                "A longest row that is the smaller singular vector: the lower bound is ~S and sigma_1 is ~S." (aref out 0) sigma))
      ;; A single row: its length is sigma_1, reached from the row itself and by its length alone.
      (let ((row (csc-from-entries 1 3 '((0 0 3) (0 1 -4) (0 2 12)))))
        (assert (= 0 (rd-caller:bounds-code row 0 (zeros 3) (zeros 1) out)))
        (assert (<= (* 13d0 (- 1d0 1d-12)) (aref out 0) 13d0 (aref out 1)) () "A single row's bounds are ~S." out))
      ;; Lengths and shared arrays are typed errors.
      (assert (= 92 (rd-caller:bounds-code matrix 5 (zeros 3) (zeros 2) out)))
      (assert (= 92 (rd-caller:bounds-code matrix 5 (zeros 2) (zeros 2) (zeros 1))))
      (let ((shared (zeros 2)))
        (assert (= 93 (rd-caller:bounds-code matrix 5 shared shared out)))
        (assert (= 93 (rd-caller:bounds-code matrix 5 shared (zeros 2) shared)))
        (assert (= 93 (rd-caller:bounds-code matrix 5 (zeros 2) shared shared)))))
    (assert (<= widest 4d0) () "The widest pair of bounds is a factor ~S apart." widest)
    (format t "SINGULAR-BOUNDS-PASS cases=~D widest=~,3F~%" cases widest)))

(defun run-rank-deficient-outcome-tests ()
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (matrix (csc-from-entries 5 3 entries)) (kept (rd:analyze matrix))
         (nan (not-a-number)) (infinity sb-ext:double-float-positive-infinity))
    (assert (and (= 5 (rd:row-count kept)) (= 3 (rd:column-count kept))))
    ;; Before any search.
    (assert (and (not (rd:kept-found? kept)) (= 0 (rd:kept-count kept)) (= 0 (rd:left-out-count kept))
                 (= -1d0 (rd:gap-bound kept)) (= -1d0 (rd:residual-bound kept 0)) (= -1d0 (rd:proved-lower-bound kept))
                 (= 0 (rd:multiplier-count kept 0)) (= 0 (rd:multiplier-start kept 0))))
    (assert (= 1 (rd-caller:reprove-code kept matrix)))
    (assert (= 5 (rd-caller:certify-code kept 1d-9 1d-9)))
    ;; A drop tolerance that is not between 0 and 1, and the search's own refusals, leave nothing.
    (dolist (drop (list 0d0 1d0 -1d-3 2d0 nan))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 4 (rd-caller:find-code kept matrix 1d-6 drop)) () "A drop tolerance of ~S was taken." drop)
      (assert (and (not (rd:kept-found? kept)) (= -1d0 (rd:gap-bound kept)) (= 5 (rd-caller:certify-code kept 1d-9 1d-9))
                   (= 0 (rd:kept-count kept)) (= 0 (rd:left-out-count kept)) (= 0 (rd:multiplier-count kept 0)))))
    (dolist (threshold (list -1d0 nan infinity))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 3 (rd-caller:find-code kept matrix threshold 1d-12)))
      (assert (not (rd:kept-found? kept))))
    (let ((mixed (csc-from-entries 5 3 (mapcar (lambda (entry)
                                                 (list (first entry) (second entry)
                                                       (if (= 4 (first entry))
                                                           (scale-float (coerce (third entry) 'double-float) -600)
                                                           (third entry))))
                                               entries))))
      (assert (= 2 (rd-caller:find-code kept mixed 0d0 1d-12)))
      (assert (not (rd:kept-found? kept))))
    ;; A stand: two rows left out of five on three columns.
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (= 3 (rd:kept-count kept)) (= 2 (rd:left-out-count kept)) (plusp (rd:gap-bound kept))
                 (= -1d0 (rd:residual-bound kept 2)) (= 0 (rd:multiplier-count kept 2))))
    ;; Floors that cannot be used.
    (dolist (pair (list (list 0d0 1d-9) (list -1d0 1d-9) (list 1d-9 infinity) (list nan 1d-9) (list 1d-9 nan) (list 1d-3 1d-9)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 4 (rd-caller:certify-code kept (first pair) (second pair))) () "Floors ~S were taken." pair)
      (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept)))))
    ;; A floor above every singular value of the kept rows, by a factorization accurate there.
    (assert (= 2 (rd-caller:certify-code kept 1d-9 1d3)))
    ;; A certificate does not survive a reproof or a search.
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (assert (rd:certified? kept))
    (assert (= 0 (rd-caller:reprove-code kept matrix)))
    (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept))))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept))))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (assert (= 4 (rd-caller:find-code kept matrix 1d-6 2d0)))
    (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept))))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    ;; A matrix of another pattern or shape is a typed error from a reproof and from a search.
    (let ((gap (rd:gap-bound kept)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 91 (rd-caller:reprove-code kept (csc-from-entries 5 3 (cons '(0 2 1) entries)))))
      (assert (= 92 (rd-caller:reprove-code kept (csc-from-entries 6 3 entries))))
      ;; The values held were not touched, and what was proved of them stands.
      (assert (and (<= 0d0 gap) (= gap (rd:gap-bound kept)) (rd:certified? kept)) ()
              "After a reproof's typed error the gap bound is ~S, it was ~S, and a certificate stands: ~S."
              (rd:gap-bound kept) gap (rd:certified? kept)))
    (assert (= 91 (rd-caller:find-code kept (csc-from-entries 5 3 (cons '(0 2 1) entries)) 1d-6 1d-12)))
    ;; Two kept rows 4e-8 apart: their smallest singular value is about 2e-8. A floor of 1e-6 is
    ;; above it, and the certificate says the rows were not proved above the floor. A floor of
    ;; 1e-8 and below is below it, and true. The first proof's own error at such a floor is larger
    ;; than the floor and the second's than the square of the singular value; until 0.24.0 the
    ;; outcome was CertificateUnresolved, and the third proof now certifies it, exactly truly.
    ;; Rows 1e-6 apart are resolved by the first, and what is proved of them is exactly true.
    (flet ((pair (gap) (list '(0 0 1) '(0 1 1) '(1 0 1) (list 1 1 (+ 1d0 gap)))))
      (let* ((close (csc-from-entries 2 2 (pair 4d-8))) (kept (rd:analyze close)))
        (assert (= 0 (rd-caller:find-code kept close 0d0 1d-12)))
        (assert (= 2 (rd:kept-count kept)) () "The premise: rows 4e-8 apart are both kept; ~D were." (rd:kept-count kept))
        (assert (= 2 (rd-caller:certify-code kept 1d-300 1d-6)))
        (dolist (floor '(1d-8 1d-9 1d-10 1d-12))
          (assert (= 0 (rd-caller:certify-code kept 1d-300 floor)) () "Rows 4e-8 apart at a floor of ~E: ~D." floor
                  (rd-caller:certify-code kept 1d-300 floor))
          (assert (= 3 (rd-caller:proof-code kept)))
          (assert (and (rd:certified? kept) (>= (rd:proved-lower-bound kept) 1.9d-8)
                       (rd-proved-p (dr-dense 2 2 (pair 4d-8)) kept 2 (rd:proved-lower-bound kept)))
                  () "Rows 4e-8 apart: the bound proved is ~S." (rd:proved-lower-bound kept)))
        ;; Above their smallest singular value there is still no certificate.
        (assert (/= 0 (rd-caller:certify-code kept 1d-300 2.1d-8)))
        (assert (and (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept)))))
      (let* ((apart (csc-from-entries 2 2 (pair 1d-6))) (kept (rd:analyze apart)))
        (assert (= 0 (rd-caller:find-code kept apart 0d0 1d-12)))
        (assert (= 0 (rd-caller:certify-code kept 1d-300 1d-10)))
        (assert (and (> (rd:proved-lower-bound kept) 1d-7)
                     (rd-proved-p (dr-dense 2 2 (pair 1d-6)) kept 2 (rd:proved-lower-bound kept)))
                () "Rows 1e-6 apart: the bound proved is ~S." (rd:proved-lower-bound kept))))
    ;; No row left out: a gap bound of zero, and a certificate on the kept rows alone.
    (let* ((full (csc-from-entries 2 2 '((0 0 2) (1 0 1) (1 1 3)))) (kept (rd:analyze full)))
      (assert (= 0 (rd-caller:find-code kept full 1d-6 1d-12)))
      (assert (and (= 0 (rd:left-out-count kept)) (= 0d0 (rd:gap-bound kept))))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (rd-proved-p (dr-dense 2 2 '((0 0 2) (1 0 1) (1 1 3))) kept 2 (rd:proved-lower-bound kept))))
    ;; One row on one column. Its singular value is 5; the ladder of bounds tried starts at half
    ;; of one, so a floor of 3 is proved only by trying the floor itself, and is then what is
    ;; proved; a floor of 6 is above the row.
    (let* ((one (csc-from-entries 1 1 '((0 0 5)))) (kept (rd:analyze one)))
      (assert (= 0 (rd-caller:find-code kept one 1d-6 1d-12)))
      (assert (and (= 1 (rd:kept-count kept)) (= 0d0 (rd:gap-bound kept)) (= 0 (rd-caller:certify-code kept 1d-9 1d-9))
                   (<= 1d-9 (rd:proved-lower-bound kept) 5d0))
              () "One entry of 5: kept ~D, proved ~S." (rd:kept-count kept) (rd:proved-lower-bound kept))
      (assert (and (= 0 (rd-caller:certify-code kept 1d-9 3d0)) (= 3d0 (rd:proved-lower-bound kept)))
              () "One entry of 5 at a floor of 3: proved ~S." (rd:proved-lower-bound kept))
      (assert (= 2 (rd-caller:certify-code kept 1d-9 6d0))))
    ;; The drop is relative to each vector's own largest entry at a kept row. Row 2 is row 0
    ;; over 1024, and row 3 is that plus row 1. Cut at a half, row 2's vector keeps its one entry
    ;; of 1/1024, and row 3's keeps the entry of 1 and loses the one of 1/1024; what is lost is
    ;; row 0 over 1024, whose length is the root of 5, and the bound says so.
    (let* ((entries '((0 0 1024) (0 1 2048) (1 1 1) (1 2 1) (2 0 1) (2 1 2) (3 0 1) (3 1 3) (3 2 1)))
           (matrix (csc-from-entries 4 3 entries)) (a (dr-dense 4 3 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (and (equalp #(2 3) (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)))
                   (equal '(1 2) (loop :for p :below 2 :collect (rd:multiplier-count kept p))))
              () "The premise: rows 2 and 3 are left out with one and two entries; rows ~S with ~S were."
              (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept))
              (loop :for p :below (rd:left-out-count kept) :collect (rd:multiplier-count kept p)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 0.5d0)))
      (assert (and (equal '(1 1) (loop :for p :below 2 :collect (rd:multiplier-count kept p)))
                   (= (/ -1d0 1024) (aref (rd:multiplier-values kept) (rd:multiplier-start kept 0)))
                   (= 1 (aref (rd:multiplier-rows kept) (rd:multiplier-start kept 1)))
                   (= -1d0 (aref (rd:multiplier-values kept) (rd:multiplier-start kept 1))))
              () "Cut at a half the vectors hold ~S entries, ~S at rows ~S."
              (loop :for p :below 2 :collect (rd:multiplier-count kept p)) (subseq (rd:multiplier-values kept) 0 2)
              (subseq (rd:multiplier-rows kept) 0 2))
      (rd-check-bounds "a relative drop" kept matrix a 4)
      (assert (and (<= (rd:residual-bound kept 0) 1d-12) (<= (sqrt 5d0) (rd:residual-bound kept 1) (* (sqrt 5d0) (+ 1d0 1d-12))))
              () "Cut at a half the bounds are ~S and ~S." (rd:residual-bound kept 0) (rd:residual-bound kept 1)))
    ;; The proof's margin. Two kept rows, a rotation times diag(1, 1/16), so that their smallest
    ;; singular value is 1/16 to rounding, above it or below; and 1/16 is the first bound the
    ;; ladder tries. A factorization at exactly that bound cannot tell the two apart, so what is
    ;; proved must be a bound the margin covers, and must be true.
    (let ((below 0))
      (dolist (triple '((3 4 5) (5 12 13) (8 15 17) (7 24 25) (20 21 29) (12 35 37) (9 40 41) (28 45 53) (11 60 61) (16 63 65)))
        (dolist (swap '(nil t))
          (let* ((c (/ (coerce (if swap (second triple) (first triple)) 'double-float) (third triple)))
                 (s (/ (coerce (if swap (first triple) (second triple)) 'double-float) (third triple)))
                 (entries (list (list 0 0 c) (list 0 1 (- (* s 0.0625d0))) (list 1 0 s) (list 1 1 (* c 0.0625d0))))
                 (matrix (csc-from-entries 2 2 entries)) (a (dr-dense 2 2 entries)) (kept (rd:analyze matrix)))
            (assert (= 0 (rd-caller:find-code kept matrix 1d-9 1d-12)))
            (assert (and (= 2 (rd:kept-count kept)) (= 0 (rd-caller:certify-code kept 1d-9 1d-9))))
            (unless (rd-proved-p a kept 2 0.0625d0) (incf below))
            (assert (rd-proved-p a kept 2 (rd:proved-lower-bound kept)) ()
                    "Rows with a smallest singular value at 1/16 to rounding, ~S ~S: ~S was proved and is false." triple swap
                    (rd:proved-lower-bound kept)))))
      (assert (>= below 4) () "The premise: some of the twenty have their singular value at or below 1/16; ~D do." below))
    ;; A row with no entry and a row of stored zeros beside real rows: both are left out with a
    ;; vector of one entry, their own, and bounds that are true of a product that is exactly zero.
    (let* ((entries '((0 0 1) (0 1 2) (2 0 0) (2 1 0) (3 0 2) (3 1 4) (4 1 5)))
           (matrix (csc-from-entries 5 2 entries)) (a (dr-dense 5 2 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (and (= 2 (rd:kept-count kept)) (equalp #(1 2 3) (subseq (rd:left-out-rows kept) 0 3))
                   (equal '(0 0 1) (loop :for p :below 3 :collect (rd:multiplier-count kept p))))
              () "Rows left out ~S with ~S entries." (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept))
              (loop :for p :below (rd:left-out-count kept) :collect (rd:multiplier-count kept p)))
      (rd-check-bounds "an empty row and a row of zeros" kept matrix a 5)
      (assert (and (<= (rd:residual-bound kept 0) 1d-300) (<= (rd:residual-bound kept 1) 1d-150)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (rd-proved-p a kept 5 (rd:proved-lower-bound kept))))
    ;; A matrix of stored zeros: no row is kept, the statement about the kept rows is empty, and
    ;; the certificate is the gap bound's alone. Proved again for a matrix that is not zero, the
    ;; vectors bound nothing below its entries, and the certificate is refused on the gap.
    (let* ((zero (csc-from-entries 2 2 '((0 0 0) (1 1 0)))) (kept (rd:analyze zero)))
      (assert (= 0 (rd-caller:find-code kept zero 1d-6 1d-12)))
      (assert (and (= 0 (rd:kept-count kept)) (= 2 (rd:left-out-count kept)) (<= 0d0 (rd:gap-bound kept) 1d-150)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:reprove-code kept (csc-from-entries 2 2 '((0 0 3) (1 1 4))))))
      (assert (<= 5d0 (rd:gap-bound kept) 5.000001d0) () "The gap bound of diag(3, 4) with nothing kept is ~S." (rd:gap-bound kept))
      (assert (= 1 (rd-caller:certify-code kept 1d-9 1d-9))))
    ;; A bound that cannot be held. A row 2^-510 of another is kept and the other left out with a
    ;; multiplier of 2^510; against values where the kept row is of ordinary size the product's
    ;; square is beyond the format. The vectors stand, the bounds and any certificate do not, and
    ;; a reproof against values that can be bounded restores them.
    (let* ((n 8)
           (small (append (loop :for j :below n :collect (list 0 j (scale-float 1d0 -510)))
                          (loop :for j :below n :collect (list 1 j 1d0))))
           (large (append (loop :for j :below n :collect (list 0 j 1.9d0)) (loop :for j :below n :collect (list 1 j 1d0))))
           (matrix (csc-from-entries 2 n small)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
      (assert (and (= 1 (rd:left-out-count kept)) (= 1 (aref (rd:left-out-rows kept) 0))
                   (= (- (scale-float 1d0 510)) (aref (rd:multiplier-values kept) 0)))
              () "The premise: row 1 is left out with a multiplier of 2^510; the vector holds ~S."
              (aref (rd:multiplier-values kept) 0))
      (let ((gap (rd:gap-bound kept)))
        (assert (= 2 (rd-caller:reprove-code kept (csc-from-entries 2 n large))))
        (assert (and (rd:kept-found? kept) (not (rd:certified? kept)) (= -1d0 (rd:gap-bound kept))
                     (= -1d0 (rd:residual-bound kept 0)) (= 1 (rd:multiplier-count kept 0))
                     (= 5 (rd-caller:certify-code kept 1d-9 1d-9))))
        (assert (= 0 (rd-caller:reprove-code kept matrix)))
        (assert (= gap (rd:gap-bound kept)))))
    ;; A budget too small is the analyses' typed error.
    (assert (= 98 (rd-caller:analysis-code matrix 3)))
    (assert (= 0 (rd-caller:analysis-code matrix 200)))
    ;; Steady state: proving the bounds again and certifying allocate nothing.
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (allocation-check "kept-rows-loop" (lambda () (assert (= 0 (rd-caller:kept-loop kept matrix 1d-9 1d-9 1)))))
    (format t "RANK-DEFICIENT-OUTCOMES-PASS~%")))

(defparameter *rank-deficient-public-control*
  "(declare probe (coalton-linalg/sparse/rank-deficient:KeptRows -> UFix))
   (define (probe kept)
     (+ (coalton-linalg/sparse/rank-deficient:kept-count kept) (coalton-linalg/sparse/rank-deficient:left-out-count kept)))")

(defparameter *rank-deficient-encapsulation-probes*
  '(("kept-rows-entries-access" .
     "(declare probe (coalton-linalg/sparse/rank-deficient:KeptRows -> arr:LispArray F64))
      (define (probe kept) (.entries kept))")
    ("kept-rows-unwrapping" .
     "(declare probe (coalton-linalg/sparse/rank-deficient:KeptRows -> UFix))
      (define (probe kept)
        (match kept ((coalton-linalg/sparse/rank-deficient:MkKeptRows held) (.rows held))))")
    ("find-status-as-reprove-status" .
     "(declare probe (coalton-linalg/sparse/rank-deficient:FindStatus -> coalton-linalg/sparse/rank-deficient:ReproveStatus))
      (define (probe status) status)")
    ("reprove-status-as-certificate-status" .
     "(declare probe (coalton-linalg/sparse/rank-deficient:ReproveStatus -> coalton-linalg/sparse/rank-deficient:CertificateStatus))
      (define (probe status) status)")))

(defun run-rank-deficient-encapsulation-tests ()
  "External Coalton callers reach the handle only through its public operations, and the status types stay apart."
  (multiple-value-bind (accepted diagnostics)
      (coalton-linalg/tests/encapsulation::compile-probe "rank-deficient-public-control" *rank-deficient-public-control*)
    (assert accepted () "The valid kept-rows external caller failed:~%~A" diagnostics))
  (dolist (probe *rank-deficient-encapsulation-probes*)
    (assert (not (coalton-linalg/tests/encapsulation::compile-probe (car probe) (cdr probe))) ()
            "External caller ~A compiled despite required rejection." (car probe)))
  (dolist (name '("MKKEPTROWS" "KEPTSTORAGE"))
    (multiple-value-bind (symbol visibility) (find-symbol name "COALTON-LINALG/SPARSE/RANK-DEFICIENT")
      (assert (and symbol (eq visibility ':internal)) ()
              "Storage constructor ~A must exist and remain internal; visibility is ~S." name visibility)))
  (format t "RANK-DEFICIENT-ENCAPSULATION-PASS rejected=~D public-control=1~%" (length *rank-deficient-encapsulation-probes*)))

;;; ---- The step ------------------------------------------------------------------------------

(defun rd-b-matrix (a kept m)
  "B exactly: the stored matrix with each row left out replaced by its kept combination of the kept rows, the
multipliers being the kept vector's stored doubles with the sign changed."
  (let* ((n (array-dimension a 1)) (b (rect m n (lambda (i j) (aref a i j)))) (rows (rd:multiplier-rows kept))
         (values (rd:multiplier-values kept)))
    (dotimes (p (rd:left-out-count kept) b)
      (let ((own (aref (rd:left-out-rows kept) p)) (start (rd:multiplier-start kept p)))
        (dotimes (j n)
          (setf (aref b own j)
                (loop :for e :below (rd:multiplier-count kept p)
                      :sum (* (- (rational (aref values (+ start e)))) (aref a (aref rows (+ start e)) j)))))))))

(defun rd-distance-squared (step exact)
  "The exact squared distance of the step written, a vector of doubles, from minus an exact solution."
  (loop :for x :across step :for e :in exact :sum (expt (+ (rational x) e) 2)))

(defun rd-check-step (label kept a m residual step)
  "Both bounds of the standing step hold exactly: the solve's against the exact step for B, and, where the stored
matrix has exactly the kept count for its rank, the whole one against its exact minimum-norm least squares
step. Returns the two exact squared distances; the second is nil where the rank is not the kept count."
  (let* ((b-values (coerce residual 'list)) (rhs (mapcar #'rational b-values))
         (for-b (rd-distance-squared step (exact-minimum-norm (rd-b-matrix a kept m) rhs)))
         (solve-bound (rd:step-solve-bound kept)) (whole-bound (rd:step-bound kept))
         (ranked (= (dr-rank a) (rd:kept-count kept)))
         (for-a (and ranked (rd-distance-squared step (exact-minimum-norm a rhs)))))
    ;; The bound from the norms alone contains the solve's; the measured one is of the step as computed and may be
    ;; the smaller of the two.
    (assert (and (rd:step-taken? kept) (<= 0d0 solve-bound) (<= 0d0 whole-bound)
                 (or (rd:step-bound-measured? kept) (<= solve-bound whole-bound)))
            () "~A: the bounds are ~S and ~S." label solve-bound whole-bound)
    (assert (<= for-b (expt (rational solve-bound) 2)) ()
            "~A: the step is ~E from the exact step for B, and the solve's bound is ~E." label (sqrt (float for-b 1d0))
            solve-bound)
    (when ranked
      (assert (<= for-a (expt (rational whole-bound) 2)) ()
              "~A: the step is ~E from the exact step, and its bound is ~E." label (sqrt (float for-a 1d0)) whole-bound))
    (values for-b for-a)))

(defun rd-seeded-vector (state count)
  (let ((v (zeros count)))
    (dotimes (i count v) (setf (aref v i) (coerce (- (random 13 state) 6) 'double-float)))))

(defun run-step-exact-tests ()
  (let ((state (sb-ext:seed-random-state 20261124)) (cases 0) (stale 0) (stale-refused 0) (moved 0)
        (tally (make-list (1+ rd:correction-limit) :initial-element 0)) (widest 0d0))
    (loop :for (bases columns extras) :in '((2 4 1) (3 5 2) (4 6 3) (5 5 4) (6 9 5) (4 4 2) (7 10 6) (3 6 0))
          :do (dotimes (repeat 5)
                (multiple-value-bind (entries m) (rd-redundant-entries state bases columns extras)
                  (let* ((label (format nil "step, ~D+~D rows by ~D #~D" bases extras columns repeat))
                         (matrix (csc-from-entries m columns entries)) (a (dr-dense m columns entries))
                         (kept (rd:analyze matrix)) (out (zeros columns)))
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    (assert (= 1 (rd-caller:step-code kept (zeros m) out)) () "~A: a step was taken with no certificate." label)
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                    ;; Two residuals: one anywhere, one in the range of the matrix.
                    (dolist (residual (list (rd-seeded-vector state m)
                                            (let ((x (rd-seeded-vector state columns)) (r (zeros m)))
                                              (dolist (entry entries r)
                                                (incf (aref r (first entry)) (* (third entry) (aref x (second entry))))))))
                      (incf cases)
                      (assert (= 0 (rd-caller:step-code kept residual out)) () "~A: the step gave ~D." label
                              (rd-caller:step-code kept residual out))
                      (rd-check-step label kept a m residual out)
                      (incf (nth (rd:step-corrections kept) tally))
                      ;; Fresh vectors: the whole bound is rounding beside the step and the residual.
                      (let ((size (+ (sqrt (loop :for x :across out :sum (* x x))) (sqrt (loop :for x :across residual :sum (* x x))))))
                        (setf widest (max widest (/ (rd:step-bound kept) (max size 1d-300))))
                        (assert (<= (rd:step-bound kept) (* 1d-9 size)) () "~A: the bound is ~E beside a size of ~E." label
                                (rd:step-bound kept) size)))
                    ;; The kept vectors out of date on purpose, and still under the floor: every row left
                    ;; out is multiplied by 1 + 2^-12, which keeps the rank and the row space and makes
                    ;; each kept combination wrong by that much. The step for B is then not the step.
                    (when (plusp (rd:left-out-count kept))
                      (let* ((left (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list))
                             (later (mapcar (lambda (entry)
                                              (list (first entry) (second entry)
                                                    (if (member (first entry) left)
                                                        (* (third entry) (+ 1d0 (scale-float 1d0 -12)))
                                                        (third entry))))
                                            entries))
                             (other (csc-from-entries m columns later)) (b (dr-dense m columns later))
                             (anywhere (rd-seeded-vector state m))
                             (in-range (let ((x (rd-seeded-vector state columns)) (r (zeros m)))
                                         (dolist (entry later r)
                                           (incf (aref r (first entry)) (* (third entry) (aref x (second entry))))))))
                        (assert (= 0 (rd-caller:reprove-code kept other)))
                        (assert (= 1 (rd-caller:step-code kept anywhere out)))
                        (let ((floor (* 2d0 (rd:gap-bound kept))))
                          (cond
                            ((/= 0 (rd-caller:certify-code kept floor floor)) (incf stale-refused))
                            (t
                             (dolist (residual (list anywhere in-range))
                               (let ((code (rd-caller:step-code kept residual out)))
                                 (assert (member code '(0 5)) () "~A, out of date: the step gave ~D." label code)
                                 (cond
                                   ((= code 5)
                                    (incf stale-refused)
                                    (assert (>= (* 4.001d0 (rd:gap-bound kept)) (rd:proved-lower-bound kept)) ()
                                            "~A: bound not reached with a gap of ~E under a proved ~E." label
                                            (rd:gap-bound kept) (rd:proved-lower-bound kept)))
                                   (t
                                    (incf stale)
                                    (multiple-value-bind (for-b for-a)
                                        (rd-check-step (format nil "~A, out of date" label) kept b m residual out)
                                      (when (> for-a (* 4 (max for-b (expt (rational (rd:step-solve-bound kept)) 2))))
                                        (incf moved))))))))))))))))
    (assert (and (> stale 20) (> moved 10)) ()
            "The premise: out-of-date vectors gave ~D steps, of which ~D were further from the exact step than from B's." stale moved)
    (format t "STEP-EXACT-PASS cases=~D out-of-date=~D of-them-moved=~D out-of-date-refused=~D by-corrections=~S widest-fresh-bound=~,2E~%"
            cases stale moved stale-refused tally widest)))

(defun run-step-scale-tests ()
  "The matrix and the residual each at its own scale give the step at scale 1 times the residual's power over the
matrix's, bit for bit, and bounds that are the first ones times the same."
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (m 5) (n 3) (residual (doubles 1d0 -2d0 3d0 5d0 -4d0)) (cases 0))
    (flet ((at (matrix-power residual-power)
             (let* ((matrix (csc-from-entries m n (mapcar (lambda (entry)
                                                            (list (first entry) (second entry)
                                                                  (scale-float (coerce (third entry) 'double-float) matrix-power)))
                                                          entries)))
                    (kept (rd:analyze matrix)) (floor (scale-float 1d-6 matrix-power)) (out (zeros n))
                    (r (map '(simple-array double-float (*)) (lambda (x) (scale-float x residual-power)) residual)))
               (assert (= 0 (rd-caller:find-code kept matrix floor 1d-12)))
               (assert (= 0 (rd-caller:certify-code kept floor floor)))
               (assert (= 0 (rd-caller:step-code kept r out)) () "At 2^~D and 2^~D the step gave ~D." matrix-power residual-power
                       (rd-caller:step-code kept r out))
               (list out (rd:step-solve-bound kept) (rd:step-bound kept) (rd:step-corrections kept)))))
      (let ((reference (at 0 0)))
        (dolist (powers '((-900 0) (900 0) (0 -900) (0 900) (500 -500) (-500 500) (-400 -400) (300 300) (-1000 -1000)))
          (let* ((scaled (at (first powers) (second powers))) (shift (- (second powers) (first powers))))
            (incf cases)
            (assert (same-bits-p (map '(simple-array double-float (*)) (lambda (x) (scale-float x shift)) (first reference))
                                 (first scaled))
                    () "At 2^~D and 2^~D the step is ~S, and scaled from scale 1 it is ~S." (first powers) (second powers)
                    (first scaled) (map 'vector (lambda (x) (scale-float x shift)) (first reference)))
            ;; A bound below the normal range is rounded upward, so it is compared from both sides.
            (flet ((scaled-bound-p (first-bound bound)
                     (let ((exact (* (rational first-bound) (expt 2 shift))))
                       (if (>= exact least-positive-normalized-double-float)
                           (= exact (rational bound))
                           (<= exact (rational bound) (+ exact (* 2 (rational least-positive-double-float))))))))
              (assert (and (scaled-bound-p (second reference) (second scaled)) (scaled-bound-p (third reference) (third scaled))
                           (= (fourth reference) (fourth scaled)))
                      () "At 2^~D and 2^~D the bounds are ~S and ~S; at scale 1 they are ~S and ~S." (first powers)
                      (second powers) (second scaled) (third scaled) (second reference) (third reference)))))))
    (format t "STEP-SCALE-PASS cases=~D~%" cases)))

(defun run-step-subnormal-tests ()
  "A step below the normal range is rounded entry by entry when it is written, by up to half the smallest
positive number each, and the two bounds are of the step as written: the rounding of the step's own entries
is in them. With five entries at ties the distance is 1.118 of that number, above a bound that held only the
rounding of its own product."
  (let ((cases 0) (worst 0))
    (dolist (order '(1 2 5 9))
      (dolist (extra '(-15 -14 -3))
        (let* ((big (scale-float 1d0 1000))
               (matrix (csc-from-entries order order (loop :for i :below order :collect (list i i big))))
               (kept (rd:analyze matrix)) (floor (* big 1d-6))
               ;; (1 + 2^extra) 2^-60 over 2^1000: 2^-1060 and a part below the subnormal grid.
               (value (* (+ 1d0 (scale-float 1d0 extra)) (scale-float 1d0 -60)))
               (r (make-array order :element-type 'double-float :initial-element value)) (out (zeros order)))
          (assert (= 0 (rd-caller:find-code kept matrix floor 1d-15)))
          (assert (and (= order (rd:kept-count kept)) (= 0 (rd-caller:certify-code kept floor floor))) ()
                  "The premise: every row of 2^1000 I is kept and certified; ~D kept." (rd:kept-count kept))
          (assert (= 0 (rd-caller:step-code kept r out)))
          (assert (every (lambda (x) (< 0 (abs x) least-positive-normalized-double-float)) out) ()
                  "The premise: the step is below the normal range and not zero; it is ~S." out)
          (let* ((exact (- (/ (rational value) (rational big))))
                 (distance-squared (loop :for i :below order :sum (expt (- (rational (aref out i)) exact) 2)))
                 (eta (rational least-positive-double-float)))
            (incf cases)
            (setf worst (max worst (/ distance-squared (expt eta 2))))
            (dolist (bound (list (rd:step-solve-bound kept) (rd:step-bound kept)))
              (assert (<= distance-squared (expt (rational bound) 2)) ()
                      "Order ~D, 2^~D: the step is ~,4F of the smallest positive number from the exact one, and a bound is ~D of it."
                      order extra (sqrt (float (/ distance-squared (expt eta 2)) 1d0)) (/ (rational bound) eta))
              ;; And not more than the rounding of the bound's own product and of the step's entries.
              (assert (<= (rational bound) (* (+ 1 (ceiling (1+ order) 2)) eta)) ()
                      "Order ~D: a bound of ~D of the smallest positive number." order (/ (rational bound) eta)))))))
    (format t "STEP-SUBNORMAL-PASS cases=~D worst-distance=~,4F~%" cases (sqrt (float worst 1d0)))))

(defun run-step-outcome-tests ()
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (matrix (csc-from-entries 5 3 entries)) (a (dr-dense 5 3 entries)) (kept (rd:analyze matrix))
         (residual (doubles 1d0 -2d0 3d0 5d0 -4d0)) (out (doubles 7d0 7d0 7d0))
         (nan (not-a-number)) (infinity sb-ext:double-float-positive-infinity))
    (flet ((untouched () (assert (equalp out (doubles 7d0 7d0 7d0)) () "A refused step wrote ~S." out))
           (nothing () (assert (and (not (rd:step-taken? kept)) (= -1d0 (rd:step-bound kept)) (= -1d0 (rd:step-solve-bound kept))
                                    (= 0 (rd:step-corrections kept))))))
      (assert (= 8 rd:correction-limit))
      ;; No certificate: before a search, after one, after a refused certificate, after a reproof.
      (assert (= 1 (rd-caller:step-code kept residual out)))
      (nothing)
      (assert (and (= -1d0 (rd:solve-growth kept)) (= -1d0 (rd:solve-backward-bound kept)) (= -1d0 (rd:predicted-rate kept))))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 1 (rd-caller:step-code kept residual out)))
      (assert (= 2 (rd-caller:certify-code kept 1d-9 1d3)))
      (assert (= 1 (rd-caller:step-code kept residual out)))
      (untouched)
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= -1d0 (rd:solve-growth kept)))
      ;; Sizes and residuals that cannot be used leave everything as it was.
      (assert (= 2 (rd-caller:step-code kept (zeros 4) out)))
      (assert (= 2 (rd-caller:step-code kept (zeros 6) out)))
      (assert (= 2 (rd-caller:step-code kept residual (zeros 2))))
      (assert (= 2 (rd-caller:step-code kept residual (zeros 4))))
      (dolist (bad (list nan infinity (- infinity)))
        (let ((r (copy-seq residual)))
          (setf (aref r 3) bad)
          (assert (= 3 (rd-caller:step-code kept r out)) () "A residual holding ~S was taken." bad)))
      (untouched)
      (nothing)
      ;; A step, and what it leaves readable.
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (rd-check-step "the outcome matrix" kept a 5 residual out)
      (assert (and (plusp (rd:solve-growth kept)) (plusp (rd:solve-backward-bound kept)) (plusp (rd:predicted-rate kept))
                   (<= (rd:step-corrections kept) rd:correction-limit))
              () "Growth ~S, backward bound ~S, predicted rate ~S, ~D corrections." (rd:solve-growth kept)
              (rd:solve-backward-bound kept) (rd:predicted-rate kept) (rd:step-corrections kept))
      ;; A second step on the same certificate uses the factor the first left, and is the same step.
      (let ((first (copy-seq out)) (bound (rd:step-bound kept)) (growth (rd:solve-growth kept)))
        (fill out 7d0)
        (assert (= 0 (rd-caller:step-code kept residual out)))
        (assert (and (same-bits-p first out) (= bound (rd:step-bound kept)) (= growth (rd:solve-growth kept))))
        ;; A refused step withdraws the standing one and writes nothing.
        (fill out 7d0)
        (assert (= 2 (rd-caller:step-code kept (zeros 4) out)))
        (untouched)
        (nothing)
        (assert (= growth (rd:solve-growth kept)))
        ;; A residual of zeros: the step is zero.
        (assert (= 0 (rd-caller:step-code kept (zeros 5) out)))
        (assert (and (every #'zerop out) (<= 0d0 (rd:step-bound kept) 1d-150)) () "A residual of zeros gave ~S within ~S." out
                (rd:step-bound kept))
        ;; A step does not survive a certificate, a reproof or a search, and neither does its factor.
        (assert (= 0 (rd-caller:step-code kept residual out)))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
        (nothing)
        (assert (= -1d0 (rd:solve-growth kept)))
        (assert (= 0 (rd-caller:step-code kept residual out)))
        (assert (and (same-bits-p first out) (rd:step-taken? kept)))
        (assert (= 0 (rd-caller:reprove-code kept matrix)))
        (nothing)
        (assert (and (= -1d0 (rd:solve-growth kept)) (= 1 (rd-caller:step-code kept residual out))))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
        (assert (= 0 (rd-caller:step-code kept residual out)))
        (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
        (nothing)
        (assert (= -1d0 (rd:solve-backward-bound kept)))))
    ;; The sign and the size, by hand: two equal rows [1; 1] and the residual [1, 3]. The least
    ;; squares answer is 2, the mean, and the step is minus it; the kept row alone would give -1.
    (let* ((pair '((0 0 1) (1 0 1))) (matrix (csc-from-entries 2 1 pair)) (kept (rd:analyze matrix)) (out (zeros 1)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:step-code kept (doubles 1d0 3d0) out)))
      (assert (<= (abs (+ (aref out 0) 2d0)) 1d-14) () "Two equal rows against [1, 3]: the step is ~S." (aref out 0))
      (rd-check-step "two equal rows" kept (dr-dense 2 1 pair) 2 (doubles 1d0 3d0) out))
    ;; No row left out, on more columns than rows: the minimum-norm step, with nothing to solve
    ;; for the rows left out.
    (let* ((wide '((0 0 1) (0 1 2) (0 3 3) (1 1 1) (1 2 4) (1 3 1))) (matrix (csc-from-entries 2 4 wide))
           (kept (rd:analyze matrix)) (out (zeros 4)) (residual (doubles 3d0 -5d0)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (and (= 0 (rd:left-out-count kept)) (= 0 (rd-caller:certify-code kept 1d-9 1d-9))))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (rd-check-step "no row left out" kept (dr-dense 2 4 wide) 2 residual out)
      ;; With no row left out nothing is truncated: the bound from the norms is the solve's, and the one that
      ;; stands is that or a smaller one.
      (assert (<= 0d0 (rd:step-bound kept) (* (rd:step-solve-bound kept) (+ 1d0 1d-12))) ()
              "With no row left out the step's bound ~S is above the solve's, ~S." (rd:step-bound kept)
              (rd:step-solve-bound kept)))
    ;; Rows with no entry and rows of stored zeros beside real ones; one entry; a matrix of zeros,
    ;; whose step is zero.
    (let* ((entries '((0 0 1) (0 1 2) (2 0 0) (2 1 0) (3 0 2) (3 1 4) (4 1 5)))
           (matrix (csc-from-entries 5 2 entries)) (kept (rd:analyze matrix)) (out (zeros 2))
           (residual (doubles 1d0 2d0 3d0 4d0 5d0)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (rd-check-step "an empty row and a row of zeros" kept (dr-dense 5 2 entries) 5 residual out))
    (let* ((one (csc-from-entries 1 1 '((0 0 5)))) (kept (rd:analyze one)) (out (zeros 1)))
      (assert (= 0 (rd-caller:find-code kept one 1d-6 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:step-code kept (doubles 10d0) out)))
      (assert (<= (abs (+ (aref out 0) 2d0)) 1d-14) () "One entry of 5 against 10: the step is ~S." (aref out 0)))
    ;; Steps that are not numbers the format holds, on one entry: 1 over 3, 1 over 7, 2 over 3 and
    ;; the like. The step written is a rounded number and its residual can compute to exactly
    ;; zero; the bound must still be above the distance to the exact quotient, which is not zero.
    (let ((nonzero 0))
      (dolist (pair '((3 1) (7 1) (3 2) (11 5) (13 1) (9 7) (49 1) (6 5)))
        (let* ((entries (list (list 0 0 (first pair)))) (one (csc-from-entries 1 1 entries)) (kept (rd:analyze one))
               (out (zeros 1)) (residual (doubles (coerce (second pair) 'double-float))))
          (assert (= 0 (rd-caller:find-code kept one 1d-6 1d-12)))
          (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
          (assert (= 0 (rd-caller:step-code kept residual out)))
          (multiple-value-bind (for-b for-a) (rd-check-step (format nil "one entry, ~S" pair) kept (dr-dense 1 1 entries) 1 residual out)
            (declare (ignore for-b))
            (when (plusp for-a) (incf nonzero)))))
      (assert (>= nonzero 6) () "The premise: the quotients are not numbers the format holds; ~D of 8 steps were inexact." nonzero))
    (let* ((zero (csc-from-entries 2 2 '((0 0 0) (1 1 0)))) (kept (rd:analyze zero)) (out (doubles 7d0 7d0)))
      (assert (= 0 (rd-caller:find-code kept zero 1d-6 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:step-code kept (doubles 3d0 4d0) out)) () "A matrix of zeros: the step gave ~D."
              (rd-caller:step-code kept (doubles 3d0 4d0) out))
      (assert (and (every #'zerop out) (<= 0d0 (rd:step-bound kept) 1d-100)) () "A matrix of zeros gave the step ~S within ~S." out
              (rd:step-bound kept)))
    ;; Where the bound from the norms has no solution. One kept row [1, 0] and a second that was equal
    ;; to it when the vector was found and is 1.3 times it now: the gap bound is 0.3 and the kept row
    ;; is proved above 0.35, so the certificate holds between them, and four times the gap is not
    ;; below what is proved. Until 0.22.5 that was StepBoundNotReached; the bound measured from the
    ;; step has no such condition, and is held here against the exact step, 0.145 away.
    (let* ((kept-matrix (csc-from-entries 2 2 '((0 0 1) (1 0 1)))) (kept (rd:analyze kept-matrix)) (out (doubles 7d0 7d0)))
      (assert (= 0 (rd-caller:find-code kept kept-matrix 1d-6 1d-12)))
      (assert (= 0 (rd-caller:reprove-code kept (csc-from-entries 2 2 '((0 0 1) (1 0 1.3d0))))))
      (assert (<= 0.3d0 (rd:gap-bound kept) 0.3001d0) () "The premise: a gap bound of 0.3; it is ~S." (rd:gap-bound kept))
      (assert (= 0 (rd-caller:certify-code kept 0.35d0 0.35d0)))
      (assert (= 0 (rd-caller:step-code kept (doubles 1d0 1d0) out)))
      (assert (and (rd:step-taken? kept) (rd:step-bound-measured? kept)) () "The step's bound is not the measured one.")
      (multiple-value-bind (for-b for-a) (rd-check-step "rows 1.3 apart" kept (dr-dense 2 2 '((0 0 1) (1 0 1.3d0))) 2 (doubles 1d0 1d0) out)
        (declare (ignore for-b))
        (assert (and (> for-a 1/100) (<= (rd:step-bound kept) 5d0)) ()
                "The premise: the step is far from the exact one; it is ~E away, within a bound of ~E." (sqrt (float for-a 1d0))
                (rd:step-bound kept)))
      ;; The same rows 1.01 apart: the step is taken, and its bound covers the exact step.
      (let ((near '((0 0 1) (1 0 1.01d0))))
        (assert (= 0 (rd-caller:reprove-code kept (csc-from-entries 2 2 near))))
        (assert (= 0 (rd-caller:certify-code kept 0.05d0 0.05d0)))
        (assert (= 0 (rd-caller:step-code kept (doubles 1d0 1d0) out)))
        (multiple-value-bind (for-b for-a) (rd-check-step "rows 1.01 apart" kept (dr-dense 2 2 near) 2 (doubles 1d0 1d0) out)
          (assert (> for-a (* 100 (max for-b (expt (rational (rd:step-solve-bound kept)) 2)))) ()
                  "The premise: the step for B is not the exact step; the squared distances are ~E and ~E."
                  (float for-b 1d0) (float for-a 1d0)))
        ;; A residual the kept combination maps to nothing, [1, -1]: the step for B is zero and the
        ;; exact step is not, and what covers the difference is the residual outside the range.
        (assert (= 0 (rd-caller:step-code kept (doubles 1d0 -1d0) out)))
        (assert (<= (abs (aref out 0)) 1d-15) () "The premise: the step for B against [1, -1] is zero; it is ~S." (aref out 0))
        (multiple-value-bind (for-b for-a) (rd-check-step "rows 1.01 apart, a residual outside the range" kept
                                                          (dr-dense 2 2 near) 2 (doubles 1d0 -1d0) out)
          (declare (ignore for-b))
          (assert (> for-a 1d-6) () "The premise: the exact step is not zero; its squared distance is ~E." (float for-a 1d0)))))
    ;; Two rows a part in a million apart, kept both: the solve is ill conditioned, and its bound
    ;; still covers the exact step.
    (let* ((close (list (list 0 0 1) (list 0 1 1) (list 1 0 1) (list 1 1 1.000001d0)))
           (matrix (csc-from-entries 2 2 close)) (kept (rd:analyze matrix))
           (out (zeros 2)) (residual (doubles 1d0 2d0)))
      (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
      (assert (and (= 2 (rd:kept-count kept)) (= 0 (rd-caller:certify-code kept 1d-300 1d-10))))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (multiple-value-bind (for-b for-a) (rd-check-step "rows a part in a million apart" kept (dr-dense 2 2 close) 2 residual out)
        (declare (ignore for-b))
        (assert (and (> (abs (aref out 0)) 1d5) (<= (rd:step-bound kept) (* 1d-3 (abs (aref out 0))))) ()
                "Rows a part in a million apart: the step is ~S within ~S, at a squared distance of ~E." out
                (rd:step-bound kept) (float for-a 1d0))))
    ;; A large multiplier: a kept row 2^-20 the size of the row left out, which is 2^20 times it
    ;; plus another. The system of the rows left out then loses digits to cancellation; the
    ;; bound is wider for it, and still a bound.
    (dolist (power '(10 16 20 21))
      (let* ((small (scale-float 1d0 (- power)))
             (uneven (list (list 0 0 small) (list 0 1 small) (list 1 1 1) (list 1 2 1) (list 2 0 1) (list 2 1 2) (list 2 2 1)))
             (matrix (csc-from-entries 3 3 uneven)) (kept (rd:analyze matrix)) (out (zeros 3)))
        (assert (= 0 (rd-caller:find-code kept matrix 1d-9 1d-12)))
        (assert (and (= 1 (rd:left-out-count kept)) (= 2 (aref (rd:left-out-rows kept) 0))
                     (= (- (scale-float 1d0 power)) (aref (rd:multiplier-values kept) 0)))
                () "The premise: row 2 is left out with a multiplier of 2^~D; rows ~S, vector ~S." power
                (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) (subseq (rd:multiplier-values kept) 0 2))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)) () "The premise: the uneven rows are certified at 2^~D; ~D." power
                (rd-caller:certify-code kept 1d-9 1d-9))
        (dolist (residual (list (doubles 1d0 2d0 -3d0) (doubles 0.3d0 -0.7d0 0.9d0) (doubles 1d0 0d0 0d0) (doubles 0d0 0d0 1d0)))
          (assert (= 0 (rd-caller:step-code kept residual out)))
          (rd-check-step (format nil "a multiplier of 2^~D" power) kept (dr-dense 3 3 uneven) 3 residual out))
        (format t "STEP-LARGE-MULTIPLIER 2^~D: solve bound ~,2E and whole bound ~,2E of the step's norm~%" power
                (/ (rd:step-solve-bound kept) (sqrt (loop :for x :across out :sum (* x x))))
                (/ (rd:step-bound kept) (sqrt (loop :for x :across out :sum (* x x)))))))
    ;; A step that cannot be held: a residual of 2^1000 against a matrix of 2^-1000.
    (let* ((tiny (csc-from-entries 2 2 (list (list 0 0 (scale-float 1d0 -1000)) (list 1 1 (scale-float 3d0 -1000)))))
           (kept (rd:analyze tiny)) (out (doubles 7d0 7d0)) (floor (scale-float 1d-6 -1000)))
      (assert (= 0 (rd-caller:find-code kept tiny floor 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept floor floor)))
      (assert (= 6 (rd-caller:step-code kept (doubles (scale-float 1d0 1000) 1d0) out)))
      (assert (and (equalp out (doubles 7d0 7d0)) (not (rd:step-taken? kept))))
      (assert (= 0 (rd-caller:step-code kept (doubles (scale-float 1d0 20) 1d0) out)))
      (assert (<= (abs (+ 1d0 (scale-float (aref out 0) -1020))) 1d-14) () "2^20 over 2^-1000: the step is ~S." (aref out 0)))
    ;; Steady state: a reproof, a certificate and two steps allocate nothing.
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (allocation-check "kept-rows-step-loop"
                      (lambda () (assert (= 0 (rd-caller:step-loop kept matrix 1d-9 1d-9 residual out 1)))))
    (format t "STEP-OUTCOMES-PASS~%")))

(defun run-step-tests ()
  (run-step-exact-tests)
  (run-step-scale-tests)
  (run-step-subnormal-tests)
  (run-step-outcome-tests)
  (format t "STEP-TESTS-PASS~%"))

;;; ---- The refresh of kept vectors -----------------------------------------------------------

(defun rd-vectors (kept m)
  "Every kept vector as a dense vector, in order."
  (loop :for p :below (rd:left-out-count kept) :collect (rd-vector kept p m)))

(defun rd-scaled-rows (entries rows factor)
  "ENTRIES with every entry of the ROWS given multiplied by FACTOR."
  (mapcar (lambda (entry)
            (list (first entry) (second entry) (if (member (first entry) rows) (* (third entry) factor) (third entry))))
          entries))

(defun run-refresh-exact-tests ()
  "Rows left out are multiplied by 1 + 2^-12, which keeps the rank and the row space and makes each kept combination
wrong by that much. A refresh brings every bound back under its share of the target, proved against the new values
exactly; the certificate that was refused is issued; and the step is the exact step again, to a bound of rounding
size."
  (let ((state (sb-ext:seed-random-state 20261125)) (cases 0) (replaced 0) (partial 0) (everywhere 0) (iterations 0))
    (loop :for (bases columns extras) :in '((2 4 1) (3 5 2) (4 6 3) (5 5 4) (6 9 5) (4 4 2) (7 10 6))
          :do (dotimes (repeat 4)
                (multiple-value-bind (entries m) (rd-redundant-entries state bases columns extras)
                  (let* ((label (format nil "refresh, ~D+~D rows by ~D #~D" bases extras columns repeat))
                         (matrix (csc-from-entries m columns entries)) (kept (rd:analyze matrix)) (out (zeros columns)))
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    (let* ((d (rd:left-out-count kept))
                           (left (coerce (subseq (rd:left-out-rows kept) 0 d) 'list))
                           (kept-rows (rd-kept-rows kept m))
                           (factor (+ 1d0 (scale-float 1d0 -12)))
                           (later (rd-scaled-rows entries left factor))
                           (other (csc-from-entries m columns later)) (b (dr-dense m columns later))
                           (first-vectors (rd-vectors kept m)))
                      ;; Before a refresh the later values leave every vector out of date, and the bounds
                      ;; say by how much. These vectors keep their rows, so a refresh needs no certificate
                      ;; to have been issued: it is made on each vector's own rows.
                      (assert (= 0 (rd-caller:reprove-code kept other)))
                      (assert (> (rd:gap-bound kept) 1d-6))
                      (rd-check-bounds (format nil "~A, before a refresh" label) kept other b m)
                      (assert (= 0 (rd-caller:refresh-code kept other 1d-9)) () "~A: a refresh before any certificate gave ~D."
                              label (rd-caller:refresh-code kept other 1d-9))
                      (assert (and (= d (rd:refreshed-count kept)) (<= (rd:gap-bound kept) 1d-10)))
                      (rd-check-bounds (format nil "~A, refreshed before any certificate" label) kept other b m)
                      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                      ;; The same values: nothing is out of date, and nothing changes.
                      (assert (= 0 (rd-caller:refresh-code kept matrix 1d-9)))
                      (assert (and (= 0 (rd:refreshed-count kept)) (every #'same-bits-p first-vectors (rd-vectors kept m))
                                   (not (rd:certified? kept))))
                      ;; The later values, with a certificate and a step standing for the first.
                      (incf cases)
                      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                      (assert (= 0 (rd-caller:step-code kept (rd-seeded-vector state m) out)))
                      (assert (and (rd:certified? kept) (rd:step-taken? kept)))
                      (assert (= 0 (rd-caller:refresh-code kept other 1d-9)) () "~A: the refresh gave ~D." label
                              (rd-caller:refresh-code kept other 1d-9))
                      (assert (= d (rd:refreshed-count kept)) () "~A: ~D of ~D vectors were replaced." label
                              (rd:refreshed-count kept) d)
                      (incf replaced d)
                      (assert (and (equal kept-rows (rd-kept-rows kept m)) (not (rd:certified? kept)) (not (rd:step-taken? kept))
                                   (= -1d0 (rd:proved-lower-bound kept))))
                      (rd-check-bounds label kept other b m)
                      (assert (<= (rd:gap-bound kept) 1d-10) () "~A: the gap bound after the refresh is ~E." label
                              (rd:gap-bound kept))
                      ;; Each new vector is the old one with its multipliers scaled, to rounding.
                      (loop :for old :in first-vectors :for new :in (rd-vectors kept m) :for own :in left
                            :do (dotimes (i m)
                                  (let ((expected (if (= i own) 1d0 (* factor (aref old i)))))
                                    (assert (<= (abs (- (aref new i) expected)) (* 1d-9 (max 1d0 (abs expected)))) ()
                                            "~A: a refreshed vector holds ~S at row ~D, not ~S." label (aref new i) i expected))))
                      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                      (let ((residual (rd-seeded-vector state m)))
                        (assert (= 0 (rd-caller:step-code kept residual out)))
                        (rd-check-step label kept b m residual out)
                        ;; The factor of the rows left out's system is the search's, of the vectors as
                        ;; they were. A change of a part in four thousand: it preconditions this step's
                        ;; solves well, and is not made again.
                        (assert (and (= 1 (rd:system-factor-count kept)) (plusp (rd:system-iterations kept)))
                                () "~A: ~D iterations and ~D factorizations after a refresh." label (rd:system-iterations kept)
                                (rd:system-factor-count kept))
                        (incf iterations (rd:system-iterations kept))
                        (let ((size (+ (sqrt (loop :for x :across out :sum (* x x))) (sqrt (loop :for x :across residual :sum (* x x))))))
                          (assert (<= (rd:step-bound kept) (* 1d-9 size)) () "~A: after the refresh the step's bound is ~E beside ~E."
                                  label (rd:step-bound kept) size)))
                      ;; Only the first row left out moved: only its vector is replaced.
                      (when (> d 1)
                        (let* ((moved (rd-scaled-rows entries (list (first left)) factor))
                               (one-moved (csc-from-entries m columns moved)) (c (dr-dense m columns moved)))
                          (assert (= 0 (rd-caller:refresh-code kept matrix 1d-9)))
                          (assert (= d (rd:refreshed-count kept)))
                          (let ((before (rd-vectors kept m)))
                            (assert (= 0 (rd-caller:refresh-code kept one-moved 1d-9)))
                            (assert (= 1 (rd:refreshed-count kept)) () "~A: one row moved and ~D vectors were replaced." label
                                    (rd:refreshed-count kept))
                            (incf partial)
                            (loop :for old :in (rest before) :for new :in (rest (rd-vectors kept m))
                                  :do (assert (same-bits-p old new) () "~A: a vector that was not out of date changed." label))
                            (rd-check-bounds (format nil "~A, one row moved" label) kept one-moved c m)
                            (assert (<= (rd:gap-bound kept) 1d-10)))))
                      ;; Every row multiplied by a factor of its own, 1.125 to 1.5: the kept rows change
                      ;; as well, the span and the rank do not, and each multiplier changes by the ratio
                      ;; of two factors.
                      (let* ((every (mapcar (lambda (entry)
                                              (list (first entry) (second entry)
                                                    (* (third entry) (+ 1d0 (/ (+ 1 (mod (first entry) 4)) 8d0)))))
                                            entries))
                             (all-moved (csc-from-entries m columns every)) (e (dr-dense m columns every))
                             (residual (rd-seeded-vector state m)))
                        (assert (= 0 (rd-caller:refresh-code kept all-moved 1d-9)))
                        (when (> d 0) (incf everywhere (rd:refreshed-count kept)))
                        (rd-check-bounds (format nil "~A, every row moved" label) kept all-moved e m)
                        (assert (<= (rd:gap-bound kept) 1d-10) () "~A, every row moved: the gap bound is ~E." label
                                (rd:gap-bound kept))
                        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                        (assert (= 0 (rd-caller:step-code kept residual out)))
                        (rd-check-step (format nil "~A, every row moved" label) kept e m residual out)
                        (let ((size (+ (sqrt (loop :for x :across out :sum (* x x))) (sqrt (loop :for x :across residual :sum (* x x))))))
                          (assert (<= (rd:step-bound kept) (* 1d-9 size)) () "~A, every row moved: the step's bound is ~E beside ~E."
                                  label (rd:step-bound kept) size))))))))
    (assert (and (> replaced 50) (> partial 10) (> everywhere 50)) ()
            "The premise: ~D vectors replaced, ~D matrices with one row moved, ~D replaced with every row moved." replaced partial
            everywhere)
    (assert (plusp iterations) () "The premise: some step after a refresh was preconditioned; ~D iterations in all." iterations)
    (format t "REFRESH-EXACT-PASS cases=~D replaced=~D one-row-moved=~D replaced-with-every-row-moved=~D preconditioned-iterations=~D~%"
            cases replaced partial everywhere iterations)))

(defun rd-growing-entries (state bases columns extras wide)
  "A matrix with no zero entry: BASES seeded rows, then EXTRAS rows each a multiple of one of them, or with WIDE each
the sum of small multiples of two or three. The two forms have one pattern and one row space."
  (let ((rows '()))
    (dotimes (b bases)
      (push (let ((row (make-array columns)))
              (dotimes (j columns row) (setf (aref row j) (let ((v (- (random 9 state) 4))) (if (zerop v) 5 v)))))
            rows))
    (let ((base (coerce (reverse rows) 'vector)))
      (dotimes (e extras)
        (let ((row (make-array columns :initial-element 0)) (first-source (random bases state)))
          (dotimes (j columns) (setf (aref row j) (* 2 (aref (aref base first-source) j))))
          (when wide
            (dotimes (more (1+ (random 2 state)))
              (let ((source (mod (+ first-source 1 more) bases)))
                (dotimes (j columns) (incf (aref row j) (* 4 (aref (aref base source) j))))))
            ;; A row that came out with a zero is put back as the plain multiple, so that the pattern stays whole.
            (when (some #'zerop row)
              (dotimes (j columns) (setf (aref row j) (* 2 (aref (aref base first-source) j))))))
          (push row rows))))
    (let ((all (coerce (reverse rows) 'vector)))
      (loop :for i :from 0 :for row :across all
            :append (loop :for j :below columns :collect (list i j (aref row j)))))))

(defun run-refresh-wider-tests ()
  "A vector that must take rows it did not hold: rows left out that are multiples of one kept row become sums of
two or three. The rows a vector holds no longer serve, the kept rows' solve finds the others, and the bounds, the
certificate and the step are exact again. With no certificate issued the solve has no shift, and says so."
  (let ((cases 0) (widened 0) (blocked 0))
    (loop :for (bases columns extras) :in '((3 5 2) (4 6 3) (5 8 4) (4 7 2))
          :do (dotimes (repeat 5)
                (let* ((seed (+ 77 (* 13 cases)))
                       (narrow (rd-growing-entries (sb-ext:seed-random-state seed) bases columns extras nil))
                       (wide (rd-growing-entries (sb-ext:seed-random-state seed) bases columns extras t))
                       (m (+ bases extras)) (label (format nil "wider, ~D+~D rows by ~D #~D" bases extras columns repeat))
                       (matrix (csc-from-entries m columns narrow)) (later (csc-from-entries m columns wide))
                       (b (dr-dense m columns wide)) (kept (rd:analyze matrix)) (out (zeros columns))
                       (state (sb-ext:seed-random-state (+ 5 seed))))
                  (incf cases)
                  (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                  (assert (= (dr-rank b) (rd:kept-count kept)) () "~A: the premise, that the later matrix has the rank kept." label)
                  (let* ((d (rd:left-out-count kept)) (before (rd:multiplier-start kept d)) (kept-rows (rd-kept-rows kept m))
                         (first-vectors (rd-vectors kept m)))
                    ;; No certificate has been issued: the vectors that need the kept rows' solve are left.
                    (let ((code (rd-caller:refresh-code kept later 1d-9)))
                      (assert (member code '(0 3)) () "~A: a refresh with no shift gave ~D." label code)
                      (rd-check-bounds (format nil "~A, no shift" label) kept later b m)
                      (when (= code 3)
                        (incf blocked)
                        (assert (and (< (rd:refreshed-count kept) d) (> (rd:gap-bound kept) 1d-6)) ()
                                "~A: no shift, yet ~D of ~D replaced and a gap of ~E." label (rd:refreshed-count kept) d
                                (rd:gap-bound kept))
                        (assert (= 1 (rd-caller:certify-code kept 1d-9 1d-9)))))
                    ;; With one: every vector is brought under its share, whatever rows it needs.
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    (assert (every #'same-bits-p first-vectors (rd-vectors kept m)))
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                    (assert (= 0 (rd-caller:refresh-code kept later 1d-9)) () "~A: the refresh gave ~D." label
                            (rd-caller:refresh-code kept later 1d-9))
                    (assert (equal kept-rows (rd-kept-rows kept m)))
                    (rd-check-bounds label kept later b m)
                    (assert (<= (rd:gap-bound kept) 1d-10) () "~A: the gap bound after the refresh is ~E." label (rd:gap-bound kept))
                    (when (> (rd:multiplier-start kept d) before) (incf widened))
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                    (let ((residual (rd-seeded-vector state m)))
                      (assert (= 0 (rd-caller:step-code kept residual out)))
                      (rd-check-step label kept b m residual out)
                      (let ((size (+ (sqrt (loop :for x :across out :sum (* x x))) (sqrt (loop :for x :across residual :sum (* x x))))))
                        (assert (<= (rd:step-bound kept) (* 1d-9 size)) () "~A: the step's bound is ~E beside ~E." label
                                (rd:step-bound kept) size)))))))
    (assert (and (> widened 10) (> blocked 10)) ()
            "The premise: ~D of ~D cases widened a vector, and ~D were blocked with no shift." widened cases blocked)
    (format t "REFRESH-WIDER-PASS cases=~D widened=~D blocked-without-a-shift=~D~%" cases widened blocked)))

(defun run-refresh-restart-tests ()
  "A factor too far out of date to precondition with. Twelve rows left out, each a multiple of a kept row, are
multiplied by twelve different powers of two: the system of the rows left out then has a dozen eigenvalues the old
factor does not gather, the preconditioned iteration does not finish in its eight steps, and the factor is made
again. The step is the exact step either way."
  (let ((restarted 0) (cases 0))
    (dotimes (repeat 4)
      (let* ((entries (rd-growing-entries (sb-ext:seed-random-state (+ 300 repeat)) 3 5 12 nil)) (m 15) (columns 5)
             (matrix (csc-from-entries m columns entries)) (kept (rd:analyze matrix)) (out (zeros columns))
             (state (sb-ext:seed-random-state (+ 900 repeat))) (label (format nil "restart #~D" repeat)))
        (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
        (assert (= 12 (rd:left-out-count kept)) () "~A: the premise, twelve rows left out; ~D are." label (rd:left-out-count kept))
        (assert (and (= 0 (rd-caller:certify-code kept 1d-9 1d-9)) (= 1 (rd:system-factor-count kept))))
        (let* ((left (coerce (subseq (rd:left-out-rows kept) 0 12) 'list))
               (later (mapcar (lambda (entry)
                                (let ((at (position (first entry) left)))
                                  (list (first entry) (second entry)
                                        (if at (* (third entry) (scale-float 1d0 (1+ at))) (third entry)))))
                              entries))
               (other (csc-from-entries m columns later)) (b (dr-dense m columns later)) (residual (rd-seeded-vector state m)))
          (incf cases)
          (assert (= 0 (rd-caller:refresh-code kept other 1d-9)))
          (assert (and (= 12 (rd:refreshed-count kept)) (= 1 (rd:system-factor-count kept))) ()
                  "~A: ~D replaced, ~D factorizations after the refresh." label (rd:refreshed-count kept)
                  (rd:system-factor-count kept))
          (rd-check-bounds label kept other b m)
          (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
          (assert (= 0 (rd-caller:step-code kept residual out)))
          (rd-check-step label kept b m residual out)
          (let ((size (+ (sqrt (loop :for x :across out :sum (* x x))) (sqrt (loop :for x :across residual :sum (* x x))))))
            (assert (<= (rd:step-bound kept) (* 1d-9 size)) () "~A: the step's bound is ~E beside ~E." label (rd:step-bound kept) size))
          (when (= 2 (rd:system-factor-count kept))
            (incf restarted)
            (assert (<= rd:system-iteration-limit (rd:system-iterations kept)) ()
                    "~A: the factor was made again after ~D iterations." label (rd:system-iterations kept))
            ;; The next step finds the factor current: no iteration, and no factorization.
            (assert (= 0 (rd-caller:step-code kept residual out)))
            (assert (and (= 0 (rd:system-iterations kept)) (= 2 (rd:system-factor-count kept))))))))
    (assert (= 8 rd:system-iteration-limit))
    (assert (>= restarted 3) () "The premise: the factor was made again in ~D of ~D cases." restarted cases)
    (format t "REFRESH-RESTART-PASS cases=~D factor-made-again=~D~%" cases restarted)))

(defun run-refresh-outcome-tests ()
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (matrix (csc-from-entries 5 3 entries)) (kept (rd:analyze matrix))
         (nan (not-a-number)) (infinity sb-ext:double-float-positive-infinity))
    ;; Before a search; targets that cannot be used, which change nothing; another pattern or shape.
    (assert (and (= 1 (rd-caller:refresh-code kept matrix 1d-9)) (= 0 (rd:refreshed-count kept))))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (dolist (target (list 0d0 -1d-9 nan infinity))
      (assert (= 2 (rd-caller:refresh-code kept matrix target)) () "A target of ~S was taken." target)
      (assert (rd:certified? kept)))
    ;; The fraction of its share a replaced vector is corrected to: from 0, which is as far as
    ;; the corrections go, to 1; nothing else.
    (assert (= 0.0625d0 rd:default-refresh-fraction))
    (dolist (fraction (list -0.5d0 1.5d0 nan infinity))
      (assert (= 2 (rd-caller:refresh-to-code kept matrix 1d-9 fraction)) () "A fraction of ~S was taken." fraction)
      (assert (rd:certified? kept)))
    (dolist (fraction (list 0d0 0.0625d0 1d0))
      (assert (= 0 (rd-caller:refresh-to-code kept matrix 1d-9 fraction))))
    ;; A fraction of zero still takes a vector on its own rows where that is at rounding: the rows
    ;; left out a quarter larger, no certificate issued, both vectors replaced.
    (let* ((fresh (rd:analyze matrix))
           (left (progn (assert (= 0 (rd-caller:find-code fresh matrix 1d-6 1d-12)))
                        (coerce (subseq (rd:left-out-rows fresh) 0 (rd:left-out-count fresh)) 'list)))
           (later (rd-scaled-rows entries left 1.25d0)))
      (assert (= 0 (rd-caller:refresh-to-code fresh (csc-from-entries 5 3 later) 1d-9 0d0)))
      (assert (and (= 2 (rd:refreshed-count fresh)) (<= (rd:gap-bound fresh) 1d-13)) ()
              "Corrected as far as it goes: ~D replaced, a gap bound of ~S." (rd:refreshed-count fresh) (rd:gap-bound fresh))
      (rd-check-bounds "a fraction of zero" fresh (csc-from-entries 5 3 later) (dr-dense 5 3 later) 5))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    ;; The step's whole bound in its terms: none negative, and the whole no more than their sum.
    (let ((out (zeros 3)) (residual (doubles 1d0 -2d0 3d0 5d0 -4d0)))
      (assert (and (= -1d0 (rd:step-norm-term kept)) (= -1d0 (rd:step-outside-term kept)) (= 0 (rd:system-iterations kept))
                   (= 1 (rd:system-factor-count kept))))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (let ((solve (rd:step-solve-bound kept)) (in-norm (rd:step-norm-term kept)) (outside (rd:step-outside-term kept))
            (whole (rd:step-bound kept)))
        ;; The measured bound is its two terms; the one from the norms is the solve's bound and its two.
        (let ((sum (if (rd:step-bound-measured? kept) (+ in-norm outside) (+ solve in-norm outside))))
          (assert (and (plusp solve) (plusp in-norm) (plusp outside) (<= whole (* sum (+ 1d0 1d-12))) (>= whole (* 0.99d0 sum)))
                  () "The whole bound ~S and its terms ~S, ~S and ~S." whole solve in-norm outside)))
      (assert (= 0 (rd:system-iterations kept)))
      (assert (= 2 (rd-caller:step-code kept (zeros 4) out)))
      (assert (and (= -1d0 (rd:step-norm-term kept)) (= -1d0 (rd:step-outside-term kept)) (= 0 (rd:system-iterations kept)))))
    (let ((gap (rd:gap-bound kept)) (certified (rd:certified? kept)))
      (assert (= 91 (rd-caller:refresh-code kept (csc-from-entries 5 3 (cons '(0 2 1) entries)) 1d-9)))
      (assert (= 92 (rd-caller:refresh-code kept (csc-from-entries 6 3 entries) 1d-9)))
      (assert (and (<= 0d0 gap) (= gap (rd:gap-bound kept)) (eq certified (rd:certified? kept))) ()
              "After a refresh's typed error the gap bound is ~S and it was ~S." (rd:gap-bound kept) gap))
    ;; After a refused search nothing is kept, there is nothing to refresh, and the count of an
    ;; earlier refresh is not read.
    (let ((left (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list)))
      (assert (= 0 (rd-caller:refresh-code kept (csc-from-entries 5 3 (rd-scaled-rows entries left 1.25d0)) 1d-9)))
      (assert (= 2 (rd:refreshed-count kept))))
    (assert (= 4 (rd-caller:find-code kept matrix 1d-6 2d0)))
    (assert (= 0 (rd:refreshed-count kept)))
    (assert (= 1 (rd-caller:refresh-code kept matrix 1d-9)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    ;; A vector that changes its rows. Row 2 holds a stored zero in the second column and is row 0;
    ;; with a 1 there it is row 0 plus row 1, and its vector gains an entry; with the zero again
    ;; it loses it. The system of the rows left out is analyzed again each time.
    (flet ((corner (x) (list '(0 0 1) '(1 1 1) '(2 0 1) (list 2 1 x))))
      (let* ((plain (csc-from-entries 3 2 (corner 0))) (kept (rd:analyze plain)) (out (zeros 2)))
        (assert (= 0 (rd-caller:find-code kept plain 1d-6 1d-12)))
        (assert (and (= 1 (rd:left-out-count kept)) (= 2 (aref (rd:left-out-rows kept) 0)) (= 1 (rd:multiplier-count kept 0)))
                () "The premise: row 2 is left out with one entry; rows ~S, ~D entries."
                (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) (rd:multiplier-count kept 0))
        ;; The vector needs a row it does not hold, and no certificate has been issued: there is
        ;; no shift to solve with, the bound is proved as a reproof would, and nothing is replaced.
        (assert (= 3 (rd-caller:refresh-code kept (csc-from-entries 3 2 (corner 1)) 1d-9)))
        (assert (and (= 0 (rd:refreshed-count kept)) (= 1 (rd:multiplier-count kept 0)) (<= 1d0 (rd:gap-bound kept) 1.000001d0))
                () "With no shift: ~D replaced, a gap bound of ~S." (rd:refreshed-count kept) (rd:gap-bound kept))
        (assert (= 0 (rd-caller:reprove-code kept plain)))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
        (dolist (x '(1 0 3 0))
          (let ((entries (corner x)))
            (assert (= 0 (rd-caller:refresh-code kept (csc-from-entries 3 2 entries) 1d-9)))
            (assert (and (= 1 (rd:refreshed-count kept)) (= (if (zerop x) 1 2) (rd:multiplier-count kept 0))) ()
                    "With ~D in the corner: ~D replaced, ~D entries." x (rd:refreshed-count kept) (rd:multiplier-count kept 0))
            (rd-check-bounds (format nil "a corner of ~D" x) kept (csc-from-entries 3 2 entries) (dr-dense 3 2 entries) 3)
            (assert (<= (rd:gap-bound kept) 1d-12))
            (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
            (assert (= 0 (rd-caller:step-code kept (doubles 1d0 2d0 4d0) out)))
            (rd-check-step (format nil "a corner of ~D" x) kept (dr-dense 3 2 entries) 3 (doubles 1d0 2d0 4d0) out)))))
    ;; A vector that keeps its length and changes its row: row 2 is row 0, then row 1, while row 3
    ;; stays row 0. The system of the rows left out has as many entries and another pattern: the
    ;; two rows left out share a kept row, and then do not.
    (flet ((turned (a b) (list '(0 0 1) '(1 1 1) (list 2 0 a) (list 2 1 b) '(3 0 1))))
      (let* ((plain (csc-from-entries 4 2 (turned 1 0))) (kept (rd:analyze plain)) (out (zeros 2))
             (residual (doubles 1d0 2d0 4d0 -3d0)))
        (assert (= 0 (rd-caller:find-code kept plain 1d-6 1d-12)))
        (assert (and (equalp #(2 3) (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)))
                     (= 1 (rd:multiplier-count kept 0)) (= 1 (rd:multiplier-count kept 1))
                     (= 0 (aref (rd:multiplier-rows kept) 0)) (= 0 (aref (rd:multiplier-rows kept) 1)))
                () "The premise: rows 2 and 3 are left out, each as row 0; rows ~S at ~S."
                (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) (subseq (rd:multiplier-rows kept) 0 2))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
        (dolist (pair '((0 1) (1 0) (0 2)))
          (let ((entries (turned (first pair) (second pair))))
            (assert (= 0 (rd-caller:refresh-code kept (csc-from-entries 4 2 entries) 1d-9)))
            (assert (and (= 1 (rd:refreshed-count kept)) (= 1 (rd:multiplier-count kept 0))
                         (= (if (zerop (first pair)) 1 0) (aref (rd:multiplier-rows kept) 0)))
                    () "Row 2 as ~S: ~D replaced, ~D entries, at row ~D." pair (rd:refreshed-count kept)
                    (rd:multiplier-count kept 0) (aref (rd:multiplier-rows kept) 0))
            (rd-check-bounds (format nil "row 2 as ~S" pair) kept (csc-from-entries 4 2 entries) (dr-dense 4 2 entries) 4)
            (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
            (assert (= 0 (rd-caller:step-code kept residual out)))
            (rd-check-step (format nil "row 2 as ~S" pair) kept (dr-dense 4 2 entries) 4 residual out)
            (assert (<= (rd:step-bound kept) 1d-9) () "Row 2 as ~S: the step's bound is ~E." pair (rd:step-bound kept))))))
    ;; A row that no longer depends on the kept rows. Row 2 holds a stored zero in a column no kept
    ;; row reaches; with a half there it is half a unit from their span. The refresh leaves the
    ;; best combination, its bound is that distance, and the certificate refuses on the gap: the
    ;; rank has changed, and the caller searches again.
    (flet ((spur (y) (list '(0 0 1) '(1 1 1) '(2 0 1) (list 2 2 y))))
      (let* ((plain (csc-from-entries 3 3 (spur 0))) (kept (rd:analyze plain)))
        (assert (= 0 (rd-caller:find-code kept plain 1d-6 1d-12)))
        (assert (and (= 1 (rd:left-out-count kept)) (= 2 (aref (rd:left-out-rows kept) 0))))
        (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
        (let ((entries (spur 0.5d0)))
          (assert (= 0 (rd-caller:refresh-code kept (csc-from-entries 3 3 entries) 1d-9)))
          (rd-check-bounds "a row half a unit from the span" kept (csc-from-entries 3 3 entries) (dr-dense 3 3 entries) 3)
          (assert (<= 0.5d0 (rd:gap-bound kept) 0.500001d0) () "A row half a unit from the span: the gap bound is ~S."
                  (rd:gap-bound kept))
          (assert (= 1 (rd-caller:certify-code kept 1d-9 1d-9))))))
    ;; The same matrix at other scales: the same vectors bit for bit, and a gap bound times the scale.
    (flet ((at (power)
             (let* ((scaled (lambda (list) (mapcar (lambda (entry)
                                                     (list (first entry) (second entry)
                                                           (scale-float (coerce (third entry) 'double-float) power)))
                                                   list)))
                    (first-matrix (csc-from-entries 5 3 (funcall scaled entries))) (kept (rd:analyze first-matrix))
                    (floor (scale-float 1d-6 power)))
               (assert (= 0 (rd-caller:find-code kept first-matrix floor 1d-12)))
               (assert (= 0 (rd-caller:certify-code kept floor floor)))
               (let* ((left (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list))
                      (later (rd-scaled-rows (funcall scaled entries) left 1.25d0)))
                 (assert (= 0 (rd-caller:refresh-code kept (csc-from-entries 5 3 later) floor)))
                 (assert (= 2 (rd:refreshed-count kept)))
                 (list (copy-seq (rd:multiplier-rows kept)) (copy-seq (rd:multiplier-values kept)) (rd:gap-bound kept))))))
      (let ((reference (at 0)))
        (dolist (power '(-900 -300 300 900))
          (let ((scaled (at power)))
            (assert (and (equalp (first reference) (first scaled)) (same-bits-p (second reference) (second scaled))
                         (= (scale-float (third reference) power) (third scaled)))
                    () "At 2^~D the refreshed vectors are ~S with a gap bound of ~S; at scale 1 ~S and ~S." power (second scaled)
                    (third scaled) (second reference) (third reference))))))
    ;; Steady state: a refresh that replaces two vectors, a certificate and a step allocate nothing.
    (let* ((left (progn (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                        (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list)))
           (other (csc-from-entries 5 3 (rd-scaled-rows entries left 1.25d0))) (out (zeros 3))
           (residual (doubles 1d0 -2d0 3d0 5d0 -4d0)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (allocation-check "kept-rows-refresh-loop"
                        (lambda () (assert (= 0 (rd-caller:refresh-loop kept matrix other 1d-9 residual out 1))))))
    (format t "REFRESH-OUTCOMES-PASS~%")))

(defun run-refresh-error-tests ()
  "A refresh that has exchanged its vectors and then cannot analyze the system of the rows left out, for
want of entries: nothing proved of the old vectors may stand beside the new ones. Sixteen rows in a chain
are kept and sixteen copies left out, each with a vector of one entry; changed to (1, 1.25) every copy has
left the span and its refreshed vector holds all sixteen kept rows, so the system is full."
  (flet ((chain (second)
           (csc-from-entries 32 17 (append (loop :for i :below 16 :append (list (list i i 1d0) (list i (1+ i) 1d0)))
                                           (loop :for j :below 16
                                                 :append (list (list (+ 16 j) j 1d0) (list (+ 16 j) (1+ j) second)))))))
    (let* ((first (chain 1d0)) (second (chain 1.25d0)) (kept (rd:analyze-with-limit first 120)))
      (assert (= 0 (rd-caller:find-code kept first 1d-6 1d-12)))
      (assert (and (= 16 (rd:left-out-count kept)) (= 1 (rd:multiplier-count kept 0))))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-3)))
      (let ((code (rd-caller:refresh-code kept second 1d-9)))
        (assert (= 98 code) () "The premise: the refresh ends in the storage error; its outcome is ~D." code))
      (assert (= 16 (rd:multiplier-count kept 0)) ()
              "The premise: the vectors were exchanged before the error; the first holds ~D rows."
              (rd:multiplier-count kept 0))
      (assert (and (= -1d0 (rd:gap-bound kept)) (= -1d0 (rd:residual-bound kept 0)) (not (rd:certified? kept))) ()
              "After the error a gap bound of ~S and a residual bound of ~S stand beside the new vectors."
              (rd:gap-bound kept) (rd:residual-bound kept 0))
      (assert (= 5 (rd-caller:certify-code kept 1d-9 1d-3)))
      (assert (= 1 (rd-caller:support-code kept 1d-6)))
      (let ((out (zeros 17)))
        (assert (= 1 (rd-caller:step-code kept (make-array 32 :element-type 'double-float :initial-element 1d0) out))))
      ;; The handle is not lost: proving the bounds again, for the vectors now held, restores it.
      (assert (= 0 (rd-caller:reprove-code kept second)))
      (assert (< 0d0 (rd:gap-bound kept) 0.3d0) () "Proved again, the gap bound is ~S." (rd:gap-bound kept))))
  (format t "REFRESH-ERROR-PASS~%"))

(defun run-refresh-tests ()
  (run-refresh-exact-tests)
  (run-refresh-wider-tests)
  (run-refresh-restart-tests)
  (run-refresh-outcome-tests)
  (run-refresh-error-tests)
  (format t "REFRESH-TESTS-PASS~%"))

;;; ---- Supports, dependent sets, and the right null-space basis ------------------------------

(defun rd-exact-multipliers (a kept m)
  "For each row left out, in order: its exact multipliers against the kept rows, w with a_t = w J_S, as a list in
the kept rows' order. The kept rows are independent, so w = (J_S J_S^T)^-1 J_S a_t."
  (let* ((kept-rows (rd-kept-rows kept m)) (r (length kept-rows)) (n (array-dimension a 1)))
    (if (zerop r)
        (loop :repeat (rd:left-out-count kept) :collect '())
        (let* ((js (dr-rows a kept-rows)) (inverse (rational-inverse (rect-product js (rect-transpose js)))))
          (loop :for p :below (rd:left-out-count kept)
                :collect (let* ((own (aref (rd:left-out-rows kept) p))
                                (b (loop :for k :below r :collect (loop :for j :below n :sum (* (aref js k j) (aref a own j))))))
                           (loop :for k :below r :collect (loop :for l :below r :for x :in b :sum (* (aref inverse k l) x)))))))))

(defun rd-exact-sets (kept m exact)
  "The dependent sets from exact multipliers: rows joined wherever a multiplier is not zero. Returns the sets that
hold a row left out, each a sorted list of rows, sorted; a row in none of them is in no dependency."
  (let ((parent (make-array m)) (kept-rows (rd-kept-rows kept m)))
    (dotimes (i m) (setf (aref parent i) i))
    (labels ((root (i) (if (= (aref parent i) i) i (setf (aref parent i) (root (aref parent i))))))
      (loop :for p :from 0 :for w :in exact
            :do (loop :for k :in kept-rows :for x :in w
                      :unless (zerop x) :do (setf (aref parent (root k)) (root (aref (rd:left-out-rows kept) p)))))
      (let ((roots (remove-duplicates (loop :for p :below (rd:left-out-count kept) :collect (root (aref (rd:left-out-rows kept) p))))))
        (sort (loop :for top :in roots :collect (loop :for i :below m :when (= (root i) top) :collect i))
              #'< :key #'first)))))

(defun rd-labelled-sets (kept m)
  "The same from the labels the library gives: the rows of each label below the row count."
  (let ((tags (rd:dependent-sets kept)))
    (sort (loop :for tag :below (rd:dependent-set-count kept)
                :collect (loop :for i :below m :when (= (aref tags i) tag) :collect i))
          #'< :key #'first)))

(defun run-support-exact-tests ()
  "The sets the library labels are the sets exact multipliers give, the stored multipliers are within the bound it
states of the exact ones, and a row in no dependency is labelled so."
  (let ((state (sb-ext:seed-random-state 20261126)) (cases 0) (sets 0) (alone 0) (several 0))
    (loop :for (bases columns extras) :in '((2 4 1) (3 5 2) (4 6 3) (5 5 4) (6 9 5) (4 4 2) (7 10 6) (8 12 3) (3 6 0))
          :do (dotimes (repeat 5)
                (multiple-value-bind (entries m) (rd-redundant-entries state bases columns extras)
                  (let* ((label (format nil "supports, ~D+~D rows by ~D #~D" bases extras columns repeat))
                         (matrix (csc-from-entries m columns entries)) (a (dr-dense m columns entries)) (kept (rd:analyze matrix)))
                    (incf cases)
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
                    (assert (= 1 (rd-caller:support-code kept 1d-6)) () "~A: classed with no certificate." label)
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                    (assert (= 0 (rd-caller:support-code kept 1d-6)) () "~A: the classing gave ~D, vector ~D entry ~D." label
                            (rd-caller:support-code kept 1d-6) (rd:undecided-vector kept) (rd:undecided-entry kept))
                    (assert (and (rd:supports-classed? kept) (= m (rd:undecided-vector kept))))
                    (let* ((exact (rd-exact-multipliers a kept m)) (kept-rows (rd-kept-rows kept m))
                           (expected (rd-exact-sets kept m exact)) (found (rd-labelled-sets kept m)))
                      ;; The bound on each vector's multipliers, exactly.
                      (loop :for p :from 0 :for w :in exact
                            :do (let* ((v (rd-vector kept p m)) (bound (rd:multiplier-error-bound kept p))
                                       (distance (loop :for k :in kept-rows :for x :in w :sum (expt (+ (rational (aref v k)) x) 2))))
                                  (assert (and (plusp bound) (<= distance (expt (rational bound) 2))) ()
                                          "~A, vector ~D: its multipliers are ~E from the exact ones, and the bound is ~E." label p
                                          (sqrt (float distance 1d0)) bound)))
                      ;; Every stored entry is a real multiplier here, and is classed in.
                      (dotimes (e (rd:multiplier-start kept (rd:left-out-count kept)))
                        (assert (= 1 (aref (rd:support-flags kept) e))))
                      (assert (equal expected found) () "~A: the sets are ~S, and exactly they are ~S." label found expected)
                      (incf sets (length found))
                      (when (> (length found) 1) (incf several))
                      ;; A row in no set carries the row count.
                      (dotimes (i m)
                        (let ((inside (some (lambda (set) (member i set)) expected)))
                          (unless inside (incf alone))
                          (assert (if inside (< (aref (rd:dependent-sets kept) i) (rd:dependent-set-count kept))
                                      (= m (aref (rd:dependent-sets kept) i)))
                                  () "~A: row ~D is labelled ~D." label i (aref (rd:dependent-sets kept) i)))))))))
    (assert (and (> sets 30) (> alone 20) (> several 3)) ()
            "The premise: ~D sets in all, ~D rows in no dependency, ~D matrices with more than one set." sets alone several)
    (format t "SUPPORT-EXACT-PASS cases=~D sets=~D rows-in-no-dependency=~D with-several-sets=~D~%" cases sets alone several)))

(defun run-support-outcome-tests ()
  (let* ((entries '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 2) (2 2 1) (3 0 1) (3 1 3) (3 2 3) (4 0 3) (4 1 2) (4 2 4)))
         (matrix (csc-from-entries 5 3 entries)) (kept (rd:analyze matrix)) (nan (not-a-number)))
    ;; Before a search, before a certificate, and cuts that cannot be used.
    (assert (and (= 5 (rd:undecided-vector kept)) (= 0 (rd:undecided-entry kept))))
    (assert (and (= 1 (rd-caller:support-code kept 1d-6)) (not (rd:supports-classed? kept)) (= 0 (rd:dependent-set-count kept))
                 (= -1d0 (rd:multiplier-error-bound kept 0)) (= 5 (rd:undecided-vector kept)) (= 0 (rd:undecided-entry kept))))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (= 1 (rd-caller:support-code kept 1d-6)))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (dolist (cut (list 0d0 1d0 -1d-6 2d0 nan))
      (assert (= 0 (rd-caller:support-code kept 1d-6)))
      (assert (= 2 (rd-caller:support-code kept cut)) () "A cut of ~S was taken." cut)
      (assert (and (not (rd:supports-classed? kept)) (= 0 (rd:dependent-set-count kept)) (= -1d0 (rd:multiplier-error-bound kept 0)))))
    ;; Classed supports do not survive a certificate, a reproof, a refresh or a search.
    (dolist (undo (list (lambda () (rd-caller:certify-code kept 1d-9 1d-9)) (lambda () (rd-caller:reprove-code kept matrix))
                        (lambda () (rd-caller:refresh-code kept matrix 1d-9)) (lambda () (rd-caller:find-code kept matrix 1d-6 1d-12))))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:support-code kept 1d-6)))
      (assert (and (rd:supports-classed? kept) (= 1 (rd:dependent-set-count kept)) (plusp (rd:multiplier-error-bound kept 0))
                   (= -1d0 (rd:multiplier-error-bound kept 2))))
      (assert (= 0 (funcall undo)))
      (assert (and (not (rd:supports-classed? kept)) (= 0 (rd:dependent-set-count kept)))))
    ;; A multiplier at the cut, above it and below it. Row 2 is row 0 plus a small multiple of row 1.
    (flet ((mixed (small) (list '(0 0 1) '(1 1 1) '(2 0 1) (list 2 1 small))))
      (dolist (trial (list (list 1d-3 0 '(0 0 0) 1) (list 1d-6 3 nil nil) (list 1d-9 0 '(0 3 0) 0)))
        (destructuring-bind (small code tags flag) trial
          (let* ((entries (mixed small)) (matrix (csc-from-entries 3 2 entries)) (kept (rd:analyze matrix)))
            (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
            (assert (and (= 1 (rd:left-out-count kept)) (= 2 (aref (rd:left-out-rows kept) 0)) (= 2 (rd:multiplier-count kept 0)))
                    () "The premise: row 2 is left out with two entries; rows ~S, ~D entries."
                    (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) (rd:multiplier-count kept 0))
            (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
            (assert (= code (rd-caller:support-code kept 1d-6)) () "A multiplier of ~S against a cut of 1e-6 gave ~D." small
                    (rd-caller:support-code kept 1d-6))
            (cond
              ((= code 3)
               (assert (and (= 0 (rd:undecided-vector kept)) (= 1 (rd:undecided-entry kept)) (not (rd:supports-classed? kept)))
                       () "Undecided at vector ~D, entry ~D." (rd:undecided-vector kept) (rd:undecided-entry kept))
               (assert (= 0 (rd-caller:reprove-code kept matrix)))
               (assert (and (= 3 (rd:undecided-vector kept)) (= 0 (rd:undecided-entry kept)))))
              (t
               (assert (and (equalp (coerce tags 'vector) (rd:dependent-sets kept)) (= 1 (rd:dependent-set-count kept))
                            (= 1 (aref (rd:support-flags kept) 0)) (= flag (aref (rd:support-flags kept) 1)))
                       () "A multiplier of ~S: labels ~S, flags ~S." small (rd:dependent-sets kept)
                       (subseq (rd:support-flags kept) 0 2))))))))
    ;; The cut is against the vector's largest entry with its own 1 counted. Row 2 is a thousandth
    ;; of row 0 plus a hundred-millionth of row 1: beside its own 1 the second multiplier is below
    ;; a millionth, and out; beside the first multiplier alone it would be above, and in.
    (let* ((entries (list (list 0 0 1) (list 1 1 1) (list 2 0 1d-3) (list 2 1 1d-8)))
           (matrix (csc-from-entries 3 2 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
      (assert (and (= 1 (rd:left-out-count kept)) (= 2 (aref (rd:left-out-rows kept) 0)) (= 2 (rd:multiplier-count kept 0))))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:support-code kept 1d-6)))
      (assert (and (equalp #(0 3 0) (rd:dependent-sets kept)) (= 1 (aref (rd:support-flags kept) 0))
                   (= 0 (aref (rd:support-flags kept) 1)))
              () "Small multipliers: labels ~S, flags ~S." (rd:dependent-sets kept) (subseq (rd:support-flags kept) 0 2)))
    ;; Kept rows a part in a million apart: the bound on the multipliers is the vector's residual
    ;; over the bound proved on the kept rows, here near 1e-8. The vector holds both kept rows and
    ;; both multipliers are near 1, so a cut below that bound classes them as one above it does:
    ;; there is no kept row left to class out. (This test once held a refusal here, for a kept row
    ;; the vector does not hold; there is none. run-support-held-tests has one that exists.)
    (let* ((close (list (list 0 0 1) (list 0 1 1) (list 1 0 1) (list 1 1 1.000001d0) (list 2 0 2) (list 2 1 2.000001d0)))
           (matrix (csc-from-entries 3 2 close)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-7 1d-12)))
      (assert (and (= 2 (rd:kept-count kept)) (= 0 (rd-caller:certify-code kept 1d-12 1d-10))) ()
              "The premise: two rows a part in a million apart are kept and certified; ~D kept." (rd:kept-count kept))
      (assert (= 0 (rd-caller:support-code kept 1d-6)))
      (assert (and (equalp #(0 0 0) (rd:dependent-sets kept)) (<= 1d-12 (rd:multiplier-error-bound kept 0) 1d-6)) ()
              "Rows a part in a million apart: labels ~S, a bound of ~S." (rd:dependent-sets kept) (rd:multiplier-error-bound kept 0))
      (assert (= 2 (rd:multiplier-count kept 0)) () "The premise: the vector holds both kept rows; it holds ~D."
              (rd:multiplier-count kept 0))
      (dolist (cut '(1d-12 1d-15))
        (let ((code (rd-caller:support-code kept cut)))
          (assert (and (= 0 code) (equalp #(0 0 0) (rd:dependent-sets kept)) (rd:supports-classed? kept)) ()
                  "A cut of ~S gave ~D and labels ~S." cut code (rd:dependent-sets kept)))))
    ;; A row of zeros and a row with no entry are each a dependent set of one; a row no vector
    ;; holds is in none.
    (let* ((entries '((0 0 1) (0 1 2) (2 0 0) (2 1 0) (3 0 2) (3 1 4) (4 1 5)))
           (matrix (csc-from-entries 5 2 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 (rd-caller:support-code kept 1d-6)))
      (assert (and (= 3 (rd:dependent-set-count kept)) (equalp #(2 0 1 2 5) (rd:dependent-sets kept))) ()
              "An empty row and a row of zeros: ~D sets, labels ~S." (rd:dependent-set-count kept) (rd:dependent-sets kept)))
    ;; The same matrix at other scales: the same labels and the same bound.
    (flet ((at (power)
             (let* ((matrix (csc-from-entries 5 3 (mapcar (lambda (entry)
                                                            (list (first entry) (second entry)
                                                                  (scale-float (coerce (third entry) 'double-float) power)))
                                                          entries)))
                    (kept (rd:analyze matrix)) (floor (scale-float 1d-6 power)))
               (assert (= 0 (rd-caller:find-code kept matrix floor 1d-12)))
               (assert (= 0 (rd-caller:certify-code kept floor floor)))
               (assert (= 0 (rd-caller:support-code kept 1d-6)))
               (list (copy-seq (rd:dependent-sets kept)) (rd:multiplier-error-bound kept 0) (rd:multiplier-error-bound kept 1)))))
      (let ((reference (at 0)))
        (dolist (power '(-900 -300 300 900))
          (assert (equalp reference (at power)) () "At 2^~D the labels and bounds are ~S; at scale 1 ~S." power (at power) reference))))
    ;; Steady state: a reproof, a certificate and a classing allocate nothing.
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (= 0 (rd-caller:support-loop kept matrix 1d-9 1d-6 1)))
    (allocation-check "kept-rows-support-loop" (lambda () (assert (= 0 (rd-caller:support-loop kept matrix 1d-9 1d-6 1)))))
    (format t "SUPPORT-OUTCOMES-PASS~%")))

(defun run-null-basis-tests ()
  "The handle on the transpose is a basis of the right null space. For a matrix whose columns depend on one
another, the kept vectors of its transpose are one vector for each column left out, with 1 at that column and 0
at every other column left out, so they are independent; there are as many as the column count less the rank;
and the bound of each holds for the exact product of the matrix with it."
  (let ((state (sb-ext:seed-random-state 20261127)) (cases 0) (vectors 0))
    (loop :for (bases rows extras) :in '((2 4 1) (3 5 2) (5 7 4) (6 6 3) (4 9 2))
          :do (dotimes (repeat 5)
                ;; A matrix of ROWS rows whose columns are BASES seeded vectors and EXTRAS combinations of them.
                (multiple-value-bind (transposed n) (rd-redundant-entries state bases rows extras)
                  (let* ((entries (mapcar (lambda (entry) (list (second entry) (first entry) (third entry))) transposed))
                         (j (dr-dense rows n entries)) (rank (dr-rank j))
                         (transpose (csc-from-entries n rows transposed)) (kept (rd:analyze transpose)))
                    (incf cases)
                    (assert (= 0 (rd-caller:find-code kept transpose 1d-6 1d-12)))
                    (assert (and (= rank (rd:kept-count kept)) (= (- n rank) (rd:left-out-count kept))) ()
                            "~D columns of rank ~D: ~D basis vectors." n rank (rd:left-out-count kept))
                    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
                    (let ((left (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list)))
                      (dotimes (p (rd:left-out-count kept))
                        (let* ((z (rd-vector kept p n)) (bound (rd:residual-bound kept p))
                               ;; J z, exactly, by the matrix itself.
                               (product (loop :for i :below rows
                                              :sum (expt (loop :for c :below n :sum (* (aref j i c) (rational (aref z c)))) 2))))
                          (incf vectors)
                          (assert (<= product (expt (rational bound) 2)) ()
                                  "A basis vector's product has norm ~E and its bound is ~E." (sqrt (float product 1d0)) bound)
                          (loop :for column :in left :for q :from 0
                                :do (assert (= (if (= q p) 1d0 0d0) (aref z column)) ()
                                            "Basis vector ~D holds ~S at the column of vector ~D." p (aref z column) q)))))))))
    (format t "NULL-BASIS-PASS cases=~D vectors=~D~%" cases vectors)))

(defun run-support-tests ()
  (run-support-exact-tests)
  (run-support-outcome-tests)
  (run-null-basis-tests)
  (format t "SUPPORT-TESTS-PASS~%"))

;;; ---- Cases from the independent review of 2026-11-23 -----------------------------------------

(defun run-certify-floor-tests ()
  "A floor that is a singular value of the kept rows exactly, where the first trial meets a pivot of zero,
and a floor so far above the rows that its product with the scale is not a number: both are rows not above
the floor, and neither is a floor below what the method resolves."
  (let* ((matrix (csc-from-entries 1 1 (list (list 0 0 5d0)))) (kept (rd:analyze matrix)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
    (assert (= 0 (rd-caller:certify-code kept 1d-9 3d0)))
    (let ((code (rd-caller:certify-code kept 1d-9 5d0)))
      (assert (= 2 code) () "The one row [5] asked at a floor of 5: outcome ~D." code))
    (assert (= 2 (rd-caller:certify-code kept 1d-9 6d0))))
  (let* ((matrix (csc-from-entries 2 2 (list (list 0 0 5d0)))) (fresh (rd:analyze matrix)))
    ;; The same on a handle with no bound remembered, and with a row of zeros left out beside it.
    (assert (= 0 (rd-caller:find-code fresh matrix 1d-6 1d-15)))
    (let ((code (rd-caller:certify-code fresh 1d-9 5d0)))
      (assert (= 2 code) () "[5] beside an empty row at a floor of 5: outcome ~D." code)))
  (dolist (order '(1 2 4))
    (let* ((matrix (csc-from-entries order order (loop :for i :below order :collect (list i i 1d0))))
           (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
      (let ((code (rd-caller:certify-code kept 1d-9 1d0)))
        (assert (= 2 code) () "The identity of order ~D asked at a floor of 1: outcome ~D." order code))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 0.5d0)))
      ;; No row is left out, the gap bound is zero, and zero is below every lower floor there is.
      (let ((code (rd-caller:certify-code kept least-positive-double-float 0.5d0)))
        (assert (and (= 0d0 (rd:gap-bound kept)) (= 0 code)) ()
                "No row left out and a lower floor of the smallest positive number: outcome ~D, gap bound ~S." code
                (rd:gap-bound kept)))))
  (let* ((matrix (csc-from-entries 1 1 (list (list 0 0 (scale-float 1d0 -600))))) (kept (rd:analyze matrix)))
    (assert (= 0 (rd-caller:find-code kept matrix (scale-float 1d0 -620) 1d-15)))
    (let ((code (rd-caller:certify-code kept 1d0 (scale-float 1d0 500))))
      (assert (= 2 code) () "A row of 2^-600 asked at a floor of 2^500: outcome ~D." code))
    ;; A floor below the row is certified as before.
    (assert (= 0 (rd-caller:certify-code kept (scale-float 1d0 -700) (scale-float 1d0 -650)))))
  ;; A bound proved below the normal range is not rounded up: 0.3 proved of [[1.5]], and then of the same
  ;; row at 2^-1021, where 0.3 times that power lies halfway between two numbers.
  (let* ((matrix (csc-from-entries 1 1 (list (list 0 0 1.5d0))))
         (tiny (csc-from-entries 1 1 (list (list 0 0 (scale-float 1.5d0 -1021))))) (kept (rd:analyze matrix)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
    (assert (and (= 0 (rd-caller:certify-code kept 1d-9 0.3d0)) (= 0.3d0 (rd:proved-lower-bound kept))) ()
            "The premise: 0.3 is proved of [[1.5]]; the bound is ~S." (rd:proved-lower-bound kept))
    (assert (= 0 (rd-caller:reprove-code kept tiny)))
    (assert (= 0 (rd-caller:certify-code kept (scale-float 1d0 -1060) (scale-float 0.25d0 -1021))))
    (let ((proved (rational (rd:proved-lower-bound kept))) (exact (* (rational 0.3d0) (expt 2 -1021))))
      (assert (/= exact (rational (float exact 1d0))) () "The premise: the exact bound is not a double.")
      (assert (<= (* (rational 0.25d0) (expt 2 -1021)) proved exact) ()
              "A bound of ~D of the smallest positive number, where the bound proved is ~D of it."
              (/ proved (rational least-positive-double-float)) (/ exact (rational least-positive-double-float)))))
  (format t "CERTIFY-FLOOR-PASS~%"))

(defun run-subnormal-singular-bounds-tests ()
  "The lower bound on the largest singular value stays a lower bound where it is below the normal range."
  (let ((eta least-positive-double-float) (cases 0))
    (dolist (case (list (list 3 1 '((0 0) (1 0) (2 0)) 3)
                        (list 3 2 '((0 0) (1 1) (2 0) (2 1)) 3)
                        (list 2 1 '((0 0) (1 0)) 2)
                        (list 5 1 '((0 0) (1 0) (2 0) (3 0) (4 0)) 5)))
      (destructuring-bind (m n places squared) case
        (dolist (multiple '(1 3 7))
          (dolist (steps '(0 30))
            (let* ((value (* multiple eta))
                   (matrix (csc-from-entries m n (mapcar (lambda (place) (list (first place) (second place) value)) places)))
                   (out (zeros 2)))
              (assert (= 0 (rd-caller:bounds-code matrix steps (zeros n) (zeros m) out)))
              (incf cases)
              ;; For one column the largest singular value is the column's length exactly; for the
              ;; other matrix it is at least the longest column's.
              (when squared
                (assert (<= (expt (rational (aref out 0)) 2) (* squared (expt (rational value) 2))) ()
                        "~D by ~D of ~D eta, ~D steps: a lower bound of ~D eta above the length, whose square is ~D eta squared."
                        m n multiple steps (/ (rational (aref out 0)) (rational eta)) (* squared multiple multiple)))
              (assert (>= (expt (rational (aref out 1)) 2) (* (or squared 2) (expt (rational value) 2))) ()
                      "~D by ~D of ~D eta: an upper bound of ~D eta." m n multiple (/ (rational (aref out 1)) (rational eta)))
              (assert (<= (aref out 0) (aref out 1))))))))
    (format t "SUBNORMAL-SINGULAR-BOUNDS-PASS cases=~D~%" cases)))

(defun run-support-held-tests ()
  "What cannot be classed out is a kept row the vector does not hold. A vector that holds every kept row,
and a matrix with no kept row, have none."
  ;; Every kept row held: [1; 1] searched, then proved again for [1; 1.01], so that the vector's bound,
  ;; 0.01 over the 0.125 proved of the kept row, is above the cut. Its one multiplier is 1, and in.
  (let* ((first (csc-from-entries 2 1 (list (list 0 0 1d0) (list 1 0 1d0))))
         (second (csc-from-entries 2 1 (list (list 0 0 1d0) (list 1 0 1.01d0))))
         (kept (rd:analyze first)))
    (assert (= 0 (rd-caller:find-code kept first 1d-6 1d-15)))
    (assert (and (= 1 (rd:kept-count kept)) (= 1 (rd:multiplier-count kept 0))))
    (assert (= 0 (rd-caller:reprove-code kept second)))
    (assert (= 0 (rd-caller:certify-code kept 0.05d0 0.05d0)))
    (let ((code (rd-caller:support-code kept 0.05d0)))
      (assert (and (= 0 code) (equalp #(0 0) (rd:dependent-sets kept)) (= 1 (rd:dependent-set-count kept))) ()
              "A vector that holds its one kept row: outcome ~D, labels ~S, undecided at ~D, ~D." code
              (rd:dependent-sets kept) (rd:undecided-vector kept) (rd:undecided-entry kept))
      (assert (>= (rd:multiplier-error-bound kept 0) 0.05d0) ()
              "The premise: the multipliers' bound, ~S, is not below the cut." (rd:multiplier-error-bound kept 0))))
  ;; No kept row at all: two rows of stored zeros, proved again for diag(3, 4) and certified at a
  ;; floor above them. Each row left out is a set of one.
  (let* ((zeros-matrix (csc-from-entries 2 2 (list (list 0 0 0d0) (list 1 1 0d0))))
         (diagonal (csc-from-entries 2 2 (list (list 0 0 3d0) (list 1 1 4d0))))
         (kept (rd:analyze zeros-matrix)))
    (assert (= 0 (rd-caller:find-code kept zeros-matrix 1d-6 1d-15)))
    (assert (and (= 0 (rd:kept-count kept)) (= 0 (rd-caller:reprove-code kept diagonal))))
    (assert (= 0 (rd-caller:certify-code kept 10d0 10d0)))
    (let ((code (rd-caller:support-code kept 1d-6)))
      (assert (and (= 0 code) (= 2 (rd:dependent-set-count kept)) (equalp #(0 1) (rd:dependent-sets kept))) ()
              "No kept row: outcome ~D, ~D sets, labels ~S." code (rd:dependent-set-count kept) (rd:dependent-sets kept))))
  ;; A kept row the vector does not hold, and a bound above the cut: that is the refusal, and the
  ;; entry named is the vector's count. Row 2 is row 0 at the search and holds row 0 alone; proved
  ;; again with 0.01 of row 1 in it, its exact multiplier there is 0.01 and its bound 0.08.
  (let* ((first (csc-from-entries 3 2 (list (list 0 0 1d0) (list 1 1 1d0) (list 2 0 1d0) (list 2 1 0d0))))
         (second (csc-from-entries 3 2 (list (list 0 0 1d0) (list 1 1 1d0) (list 2 0 1d0) (list 2 1 0.01d0))))
         (kept (rd:analyze first)))
    (assert (= 0 (rd-caller:find-code kept first 1d-6 1d-15)))
    (assert (and (= 2 (rd:kept-count kept)) (= 1 (rd:multiplier-count kept 0))) ()
            "The premise: two rows kept and a vector that holds one; ~D kept, ~D held." (rd:kept-count kept)
            (rd:multiplier-count kept 0))
    (assert (= 0 (rd-caller:reprove-code kept second)))
    (assert (= 0 (rd-caller:certify-code kept 0.05d0 0.05d0)))
    (assert (= 3 (rd-caller:support-code kept 0.05d0)))
    (assert (and (= 0 (rd:undecided-vector kept)) (= 1 (rd:undecided-entry kept)) (not (rd:supports-classed? kept))) ()
            "Undecided at vector ~D, entry ~D." (rd:undecided-vector kept) (rd:undecided-entry kept))
    ;; A cut above the bound classes it out, and row 1 is in no dependency for these kept rows.
    (assert (= 0 (rd-caller:support-code kept 0.5d0)))
    (assert (equalp #(0 3 0) (rd:dependent-sets kept)) () "Labels ~S." (rd:dependent-sets kept)))
  (format t "SUPPORT-HELD-PASS~%"))

(defun run-support-order-tests ()
  "The sets are those of the kept rows at hand. The same three rows, one circuit, in two orders: kept as
(1,0) and (0,1) the third row's multiplier at the second is 2^-8, below a cut of 2^-4, and that row is in no
dependency; kept as (1,0) and (1,2^-8) both multipliers are 2^8, and the three are one set. Each classing is
proved; they are not the same sets."
  (let ((c (scale-float 1d0 -8)))
    (flet ((labels-of (entries m n upper)
             (let* ((matrix (csc-from-entries m n entries)) (kept (rd:analyze matrix)))
               (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-15)))
               (assert (= 0 (rd-caller:certify-code kept 1d-9 upper)))
               (assert (= 0 (rd-caller:support-code kept 0.0625d0)))
               (copy-seq (rd:dependent-sets kept)))))
      (let ((one (labels-of (list (list 0 0 1d0) (list 1 1 1d0) (list 2 0 1d0) (list 2 1 c)) 3 2 1d-3))
            (other (labels-of (list (list 0 0 1d0) (list 1 0 1d0) (list 1 1 c) (list 2 1 1d0)) 3 2 1d-4)))
        (assert (and (equalp #(0 3 0) one) (equalp #(0 0 0) other)) ()
                "The same rows in two orders: labels ~S and ~S." one other))
      (let ((one (labels-of (list (list 0 0 1d0) (list 1 0 c)) 2 1 1d-3))
            (other (labels-of (list (list 0 0 c) (list 1 0 1d0)) 2 1 1d-4)))
        (assert (and (equalp #(2 0) one) (equalp #(0 0) other)) ()
                "A row and 2^-8 of it, in two orders: labels ~S and ~S." one other))))
  (format t "SUPPORT-ORDER-PASS~%"))

(defun run-support-distance-tests ()
  "The bound on a vector's multipliers where it decides something: vectors found for one matrix and proved
again for another, so that the stored multipliers are hundredths from the exact ones, the least squares
multipliers of the row against the kept rows. The exact distance is under the bound on every one."
  (let ((cases 0) (largest 0))
    (dolist (case (list (list 2 1 '((0 0 1) (1 0 1)) '((0 0 1) (1 0 1.01d0)) 0.05d0)
                        (list 3 2 '((0 0 1) (1 1 1) (2 0 1) (2 1 1)) '((0 0 1) (1 1 1) (2 0 1.02d0) (2 1 0.97d0)) 0.2d0)
                        (list 3 2 '((0 0 2) (1 1 3) (2 0 2) (2 1 -3)) '((0 0 2) (1 1 3) (2 0 2.05d0) (2 1 -3.1d0)) 0.5d0)
                        (list 4 2 '((0 0 1) (1 1 1) (2 0 1) (2 1 1) (3 0 1) (3 1 -1))
                              '((0 0 1) (1 1 1) (2 0 1.03d0) (2 1 0.98d0) (3 0 0.96d0) (3 1 -1.01d0)) 0.2d0)))
      (destructuring-bind (m n first second floor) case
        (let* ((matrix (csc-from-entries m n first)) (other (csc-from-entries m n second)) (kept (rd:analyze matrix))
               (a (dr-dense m n second)))
          (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
          (assert (= 0 (rd-caller:reprove-code kept other)))
          (assert (= 0 (rd-caller:certify-code kept floor floor)) () "~D by ~D: not certified at ~S; the gap bound is ~S." m n
                  floor (rd:gap-bound kept))
          (assert (= 0 (rd-caller:support-code kept 0.25d0)))
          (let ((kept-rows (rd-kept-rows kept m)))
            (loop :for p :from 0 :for w :in (rd-exact-multipliers a kept m)
                  :do (let* ((v (rd-vector kept p m)) (bound (rd:multiplier-error-bound kept p))
                             (distance (loop :for k :in kept-rows :for x :in w :sum (expt (+ (rational (aref v k)) x) 2))))
                        (incf cases)
                        (setf largest (max largest (/ distance (expt (rational bound) 2))))
                        (assert (>= distance (expt 1/1000 2)) ()
                                "The premise: the stored multipliers are not the exact ones; they are ~E apart."
                                (sqrt (float distance 1d0)))
                        (assert (<= distance (expt (rational bound) 2)) ()
                                "~D by ~D, vector ~D: its multipliers are ~E from the exact ones, and the bound is ~E." m n p
                                (sqrt (float distance 1d0)) bound)))))))
    (format t "SUPPORT-DISTANCE-PASS vectors=~D largest-distance-over-bound=~,3F~%" cases (sqrt (float largest 1d0)))))

(defun rd-rational-root (x digits)
  "The square root of a non-negative rational, from below, to within 10^-DIGITS over its denominator."
  (/ (isqrt (* (numerator x) (denominator x) (expt 10 (* 2 digits)))) (* (denominator x) (expt 10 digits))))

(defun rd-truncated-solution (a m r)
  "For a matrix of two columns whose two singular values differ: J_1^+ r, J_1 the matrix truncated to its larger
singular value, as (G - l2 I) J^T r / (l1 (l1 - l2)) with G = J^T J and l1 > l2 its eigenvalues. The root in
them is taken to eighty digits, so this is the exact vector to far below a rounding of a double. Second value: l2."
  (let* ((g11 (loop :for i :below m :sum (expt (aref a i 0) 2))) (g22 (loop :for i :below m :sum (expt (aref a i 1) 2)))
         (g12 (loop :for i :below m :sum (* (aref a i 0) (aref a i 1))))
         (trace (+ g11 g22)) (root (rd-rational-root (- (expt trace 2) (* 4 (- (* g11 g22) (expt g12 2)))) 80))
         (l1 (/ (+ trace root) 2)) (l2 (/ (- trace root) 2))
         (t1 (loop :for i :below m :for x :in r :sum (* (aref a i 0) x)))
         (t2 (loop :for i :below m :for x :in r :sum (* (aref a i 1) x)))
         (scale (* l1 (- l1 l2))))
    (values (list (/ (+ (* (- g11 l2) t1) (* g12 t2)) scale) (/ (+ (* g12 t1) (* (- g22 l2) t2)) scale)) l2)))

(defun run-step-truncation-tests ()
  "The whole bound where something is truncated. One row is kept and the others were equal to it when the
vectors were found; proved again they are a hundredth from it and a thousandth out of its line, so the stored
matrix has rank two and the step is that of its truncation to rank one, which is not its own step and not the
step for B. The step written is within step-bound of the truncated matrix's step."
  (let ((cases 0) (largest 0))
    (dolist (case (list (list 2 '((0 0 1) (1 0 1) (1 1 0)) '((0 0 1) (1 0 1.01d0) (1 1 0.001d0)))
                        (list 2 '((0 0 1) (1 0 1) (1 1 0)) '((0 0 1) (1 0 0.98d0) (1 1 0.004d0)))
                        (list 3 '((0 0 1) (1 0 1) (1 1 0) (2 0 1) (2 1 0))
                              '((0 0 1) (1 0 1.01d0) (1 1 0.001d0) (2 0 0.99d0) (2 1 -0.002d0)))
                        (list 3 '((0 0 2) (1 0 2) (1 1 0) (2 0 2) (2 1 0))
                              '((0 0 2) (1 0 2.03d0) (1 1 0.01d0) (2 0 1.96d0) (2 1 0.005d0)))))
      (destructuring-bind (m first second) case
        (let* ((matrix (csc-from-entries m 2 first)) (other (csc-from-entries m 2 second)) (kept (rd:analyze matrix))
               (a (dr-dense m 2 second)))
          (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
          (assert (= 1 (rd:kept-count kept)))
          (assert (= 0 (rd-caller:reprove-code kept other)))
          (assert (= 0 (rd-caller:certify-code kept 0.5d0 0.5d0)) () "Not certified; the gap bound is ~S." (rd:gap-bound kept))
          (dolist (residual (list (make-array m :element-type 'double-float :initial-element 1d0)
                                  (coerce (loop :for i :below m :collect (- (* 0.75d0 (1+ i)) 1.25d0))
                                          '(simple-array double-float (*)))))
            (let ((out (zeros 2)) (rhs (map 'list #'rational residual)))
              (assert (= 0 (rd-caller:step-code kept residual out)))
              ;; The rate predicted is of the iteration matrix's norm, the root of two times 2^-10 where
              ;; the factorization's own error adds nothing, and not of its two blocks, 2^-10 each.
              (assert (>= (rd:predicted-rate kept) (* 1.41421356d0 (expt 2d0 -10))) ()
                      "A predicted rate of ~S, under the root of two times 2^-10." (rd:predicted-rate kept))
              (multiple-value-bind (truncated l2) (rd-truncated-solution a m rhs)
                (let* ((distance (rd-distance-squared out truncated)) (bound (rational (rd:step-bound kept)))
                       (own (rd-distance-squared out (exact-minimum-norm a rhs))))
                  (incf cases)
                  (setf largest (max largest (/ distance (expt bound 2))))
                  (assert (and (= 2 (dr-rank a)) (plusp l2)) () "The premise: the stored matrix has rank two.")
                  ;; The matrix's own step is another vector: what is bounded is the truncation's.
                  (assert (> own 1/100) ()
                          "The premise: the step is not the stored matrix's own; it is ~E from that."
                          (sqrt (float own 1d0)))
                  (assert (<= distance (+ (expt bound 2) (expt 10 -60))) ()
                          "~D rows: the step is ~E from the truncated matrix's step, and step-bound is ~E." m
                          (sqrt (float distance 1d0)) (float bound 1d0)))))))))
    (format t "STEP-TRUNCATION-PASS cases=~D largest-distance-over-bound=~,3F~%" cases (sqrt (float largest 1d0)))))

(defun rd-truncated-least-squares (a m n rhs)
  "For a stored matrix of full rank in its smaller dimension whose smallest singular value is simple: J_k^+ r exactly,
J_k the matrix truncated at one less than that rank. With G the smaller Gram matrix, l its smallest eigenvalue and P
the projector onto that eigenvector, J_k^+ r is (I - P) G^-1 J^T r for a tall or square matrix and J^T (I - P) G^-1 r
for a wide one. The characteristic polynomial and the adjugate of (x I - G) come from the Faddeev-LeVerrier
recurrence in rationals; l is its only root in [c0/c1, k c0/c1], found by bisection to 2^-400 of that interval, so
the vector is exact to far below a rounding of a double. Second value: l."
  (let* ((tall (>= m n)) (k (if tall n m))
         (g (build-matrix k (lambda (p q) (if tall
                                             (loop :for i :below m :sum (* (aref a i p) (aref a i q)))
                                             (loop :for j :below n :sum (* (aref a p j) (aref a q j)))))))
         (identity (build-matrix k (lambda (p q) (if (= p q) 1 0))))
         (times (lambda (x y) (build-matrix k (lambda (p q) (loop :for s :below k :sum (* (aref x p s) (aref y s q)))))))
         (trace (lambda (x) (loop :for p :below k :sum (aref x p p))))
         ;; ms[j] multiplies x^(k-1-j) in adj(x I - G); cs[j] multiplies x^(k-1-j) in the polynomial below x^k.
         (ms (list identity)) (cs '()))
    (loop :for step :from 1 :to k
          :do (let* ((gm (funcall times g (first ms))) (c (- (/ (funcall trace gm) step))))
                (push c cs)
                (when (< step k)
                  (push (build-matrix k (lambda (p q) (+ (aref gm p q) (if (= p q) c 0)))) ms))))
    (setf ms (nreverse ms) cs (nreverse cs))
    (flet ((poly (x) (let ((value 1)) (dolist (c cs value) (setf value (+ (* value x) c)))))
           (adjugate (x) (let ((value (build-matrix k (lambda (p q) (declare (ignore p q)) 0))))
                           (dolist (mk ms value)
                             (setf value (build-matrix k (lambda (p q) (+ (* (aref value p q) x) (aref mk p q)))))))))
      (let* ((c0 (first (last cs))) (c1 (first (last cs 2)))
             (low (abs (/ c0 c1))) (high (* k low)))
        (assert (plusp (abs c0)) () "The premise: the Gram matrix is not singular.")
        ;; Exactly one root in the interval: the sign changes across it, and the next root is beyond it.
        (setf low (* low (- 1 (expt 10 -30))) high (* high (+ 1 (expt 10 -30))))
        (assert (minusp (* (signum (poly low)) (signum (poly high)))) ()
                "The premise: the smallest eigenvalue is not alone in [~E, ~E]." (float low 1d0) (float high 1d0))
        (dotimes (round 400)
          (let ((middle (/ (+ low high) 2)))
            (if (minusp (* (signum (poly low)) (signum (poly middle)))) (setf high middle) (setf low middle))))
        (let* ((l (/ (+ low high) 2)) (adj (adjugate l)) (weight (funcall trace adj))
               (inverse (let ((last-m (first (last ms)))) (build-matrix k (lambda (p q) (- (/ (aref last-m p q) c0))))))
               (keep (build-matrix k (lambda (p q) (- (if (= p q) 1 0) (/ (aref adj p q) weight))))))
          (flet ((apply-to (x v) (loop :for p :below k :collect (loop :for q :below k :for e :in v :sum (* (aref x p q) e)))))
            (values (if tall
                        (apply-to keep (apply-to inverse (loop :for j :below n
                                                               :collect (loop :for i :below m :for e :in rhs :sum (* (aref a i j) e)))))
                        (let ((w (apply-to keep (apply-to inverse rhs))))
                          (loop :for j :below n :collect (loop :for i :below m :for e :in w :sum (* (aref a i j) e)))))
                    l)))))))

(defun rd-reference-solution (kept a m n rhs)
  "The solution the step is measured against, exactly: the stored matrix's own minimum-norm least squares solution
where its rank is the kept count, and nothing is truncated; the truncated matrix's where its rank is one more."
  (if (= (dr-rank a) (rd:kept-count kept))
      (exact-minimum-norm a rhs)
      (values (rd-truncated-least-squares a m n rhs))))

(defun rd-measured-check (label kept a m n residual out &key measured tightness)
  "The standing step is within step-bound of the truncated matrix's step, exactly, whichever bound stands. Where
MEASURED, the bound is the measured one and its two terms add to it; and, where TIGHTNESS is given, the bound is at
most that many times the true distance or 1e-12 of the step's size, whichever is larger. Returns the bound over
the distance."
  (let* ((rhs (map 'list #'rational residual))
         (truncated (rd-reference-solution kept a m n rhs))
         (distance (rd-distance-squared out truncated)) (bound (rational (rd:step-bound kept)))
         (size (sqrt (loop :for x :across out :sum (* x x))))
         (terms (+ (rd:step-norm-term kept) (rd:step-outside-term kept))))
    (assert (<= distance (+ (expt bound 2) (expt 10 -60))) ()
            "~A: the step is ~E from the truncated matrix's step, and step-bound is ~E." label (sqrt (float distance 1d0))
            (float bound 1d0))
    (when measured
      (assert (rd:step-bound-measured? kept) () "~A: the bound taken is the one from the norms, ~E." label (float bound 1d0)))
    (when (rd:step-bound-measured? kept)
      (assert (<= (* 0.99d0 terms) (rd:step-bound kept) (* terms (+ 1d0 1d-12))) ()
              "~A: the measured bound ~E is not the sum of its terms, ~E and ~E." label (rd:step-bound kept)
              (rd:step-norm-term kept) (rd:step-outside-term kept)))
    (when tightness
      (assert (<= (rd:step-bound kept) (* tightness (max (sqrt (float distance 1d0)) (* 1d-12 size)))) ()
              "~A: the bound ~E is more than ~D times the distance ~E." label (rd:step-bound kept) tightness
              (sqrt (float distance 1d0))))
    (/ (rd:step-bound kept) (max (sqrt (float distance 1d0)) 1d-300))))

(defun run-step-measured-tests ()
  "The bound measured from the step itself. Three columns truncated to two, with one, two and three rows left out,
found on a matrix of rank two and proved again for one a little off it, in two ways. Rows moved every way: the
moved rows' images lie partly in the kept rows' row space, the measured bound pays for that with one more factor
of the bound proved, and the bound from the norms is the smaller. Rows moved along (6, -3, 1), which is orthogonal
to both kept rows: the images lie outside that row space, and the measured bound is the smaller. It is a bound
and not an estimate: where the step happens to have nothing along the direction cut, the distance is far below it. And a square matrix of order six, a consumer's, whose sixth singular value is 8e-11 of its first, where
the bound from the norms alone was three and a half times what its use allowed."
  (let ((cases 0) (loosest 0d0) (measured-cases 0))
    (dolist (case (list
                   ;; rows 2.. are combinations of rows 0 and 1; then each is moved a little off.
                   (list "one left out" 3 3 '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0004d0) (2 1 3.0003d0) (2 2 2.9995d0)) nil)
                   (list "two left out" 4 3 '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3) (3 0 2) (3 1 3) (3 2 -3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0004d0) (2 1 3.0003d0) (2 2 2.9995d0)
                           (3 0 2.0002d0) (3 1 2.9996d0) (3 2 -3.0005d0)) nil)
                   (list "three left out" 5 3
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3) (3 0 2) (3 1 3) (3 2 -3) (4 0 1) (4 1 1) (4 2 -3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0004d0) (2 1 3.0003d0) (2 2 2.9995d0)
                           (3 0 2.0002d0) (3 1 2.9996d0) (3 2 -3.0005d0) (4 0 0.9997d0) (4 1 1.0002d0) (4 2 -3.0001d0)) nil)
                   ;; the same rows moved along (6, -3, 1) by 1e-4, -2e-4 and 3e-4.
                   (list "one left out, moved out of the row space" 3 3 '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0006d0) (2 1 2.9997d0) (2 2 3.0001d0)) t)
                   (list "two left out, moved out of the row space" 4 3
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3) (3 0 2) (3 1 3) (3 2 -3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0006d0) (2 1 2.9997d0) (2 2 3.0001d0)
                           (3 0 1.9988d0) (3 1 3.0006d0) (3 2 -3.0002d0)) t)
                   (list "three left out, moved out of the row space" 5 3
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1) (2 1 3) (2 2 3) (3 0 2) (3 1 3) (3 2 -3) (4 0 1) (4 1 1) (4 2 -3))
                         '((0 0 1) (0 1 2) (1 1 1) (1 2 3) (2 0 1.0006d0) (2 1 2.9997d0) (2 2 3.0001d0)
                           (3 0 1.9988d0) (3 1 3.0006d0) (3 2 -3.0002d0) (4 0 1.0018d0) (4 1 0.9991d0) (4 2 -2.9997d0)) t)))
      (destructuring-bind (label m n first second measured) case
        (let* ((matrix (csc-from-entries m n first)) (other (csc-from-entries m n second)) (kept (rd:analyze matrix))
               (a (dr-dense m n second)))
          (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
          (assert (= 2 (rd:kept-count kept)) () "~A: ~D rows kept." label (rd:kept-count kept))
          (assert (= 0 (rd-caller:reprove-code kept other)))
          (assert (= 0 (rd-caller:certify-code kept 0.05d0 0.05d0)) () "~A: not certified; the gap bound is ~S." label
                  (rd:gap-bound kept))
          (assert (= 3 (dr-rank a)) () "The premise: the stored matrix has rank three.")
          (dolist (residual (list (coerce (loop :for i :below m :collect (- (* 0.75d0 (1+ i)) 1.25d0)) '(simple-array double-float (*)))
                                  (coerce (loop :for i :below m :collect (if (evenp i) 2d0 -3d0)) '(simple-array double-float (*)))
                                  (coerce (loop :for i :below m :collect (* 1d-3 (- i 1.5d0))) '(simple-array double-float (*)))))
            (let ((out (zeros n)))
              (assert (= 0 (rd-caller:step-code kept residual out)))
              (incf cases)
              (when (rd:step-bound-measured? kept) (incf measured-cases))
              (let ((ratio (rd-measured-check label kept a m n residual out :measured measured)))
                (when measured (setf loosest (max loosest ratio)))))))))
    ;; The consumer's matrix and residual, every double as it was reported. Its sixth singular value is 1.6e-13 and
    ;; its fifth 8.2e-6; the residual is 2e-5 outside the range. The bound from the norms alone was 1.1e-7, of which
    ;; 2 g rho / t^2 is nearly all, and the true distance is below 1e-15.
    (let* ((entries '((1 0 -0.00099999999999997d0) (2 0 2.274844853630259d-11) (3 0 2.378387312706594d-10)
                      (0 1 0.001d0) (1 1 -2.443381912146224d-10) (2 1 -9.310230369420751d-05) (3 1 -0.0009999999999999716d0)
                      (1 2 -0.0009999999999999716d0) (2 2 -2.443381912146224d-10) (3 2 2.377523785820966d-10) (4 2 1d-05)
                      (1 3 -2.378387312706594d-10) (2 3 0.00099999999999997d0) (3 3 -0.0009996369275596614d0) (5 3 1d-05)
                      (1 4 0.0009999999999999716d0) (3 4 -2.377523785820966d-10)
                      (1 5 2.378387312706594d-10) (3 5 0.0009996369275596614d0)))
           (matrix (csc-from-entries 6 6 entries)) (a (dr-dense 6 6 entries)) (kept (rd:analyze matrix))
           (residual (doubles 1.8370850824003198d-08 2.730793806949805d-05 1.9995707628339688d-07 -4.886694481676532d-10 0d0
                              -1.999798332555777d-05))
           (bounds (zeros 2)) (out (zeros 6)))
      (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros 6) (zeros 6) bounds)))
      (assert (= 0 (rd-caller:find-code kept matrix (* 1d-6 (aref bounds 1)) 1d-12)))
      (assert (= 5 (rd:kept-count kept)) () "The consumer's matrix: ~D rows kept." (rd:kept-count kept))
      (assert (= 0 (rd-caller:certify-code kept (* 2d-8 (aref bounds 0)) (* 2d-8 (aref bounds 1)))) ()
              "The consumer's matrix: not certified; the gap bound is ~S." (rd:gap-bound kept))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      (incf cases)
      (incf measured-cases)
      (rd-measured-check "the consumer's matrix" kept a 6 6 residual out :measured t)
      ;; What its use allows is 3.1e-8; the bound from the norms was 1.1e-7.
      (assert (<= (rd:step-bound kept) 1d-9) () "The consumer's matrix: step-bound is ~E." (rd:step-bound kept))
      (assert (>= (rd:step-solve-bound kept) 0d0)))
    ;; Where each part of the outside term is what covers the distance. Rows (4, 0, 0) and (0, 0.6, 0) are kept, the
    ;; second near the bound the certificate proves, an eighth of the scale, so that the bound is not wide; row 2 was
    ;; their sum.
    ;; - Row 2 moved by 1e-5 along the second and third columns, and a residual (-2, -2, 2) that the range as found
    ;;   does not reach: the step is nearly zero, the truncated matrix's range is tipped by the part of the move that
    ;;   lies in the kept rows' row space, and the distance is that tip times the residual. The term in the vectors'
    ;;   images covers it, within a factor eight: one power of the bound proved too few leaves it uncovered.
    ;; - Row 2 moved by 1e-5 along the first column, and a residual (4, 0, 4) in the range as found: the residual
    ;;   with the matrix itself is the move times the step, it lies in the range of C, and the term in C^T t covers
    ;;   the distance, which is more than twice the term in the multipliers.
    (dolist (case (list (list "the range tipped" '((0 0 4) (1 1 0.6d0) (2 0 4) (2 1 0.60001d0) (2 2 0.00001d0)) (doubles -2d0 -2d0 2d0) 10 8)
                        (list "a residual in the range of C" '((0 0 4) (1 1 0.6d0) (2 0 4.00001d0) (2 1 0.6d0) (2 2 0)) (doubles 4d0 0d0 4d0)
                              2 20)))
      (destructuring-bind (label second residual beyond within) case
        (let* ((first '((0 0 4) (1 1 0.6d0) (2 0 4) (2 1 0.6d0) (2 2 0)))
               (matrix (csc-from-entries 3 3 first)) (kept (rd:analyze matrix)) (a (dr-dense 3 3 second)) (out (zeros 3)))
          (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
          (assert (= 2 (rd:kept-count kept)))
          (assert (= 0 (rd-caller:reprove-code kept (csc-from-entries 3 3 second))))
          (assert (= 0 (rd-caller:certify-code kept 0.05d0 0.05d0)))
          (assert (= 0.5d0 (rd:proved-lower-bound kept)) () "The premise: the bound proved is 0.5; it is ~S." (rd:proved-lower-bound kept))
          (assert (= 0 (rd-caller:step-code kept residual out)))
          (incf cases)
          (incf measured-cases)
          (rd-measured-check label kept a 3 3 residual out :measured t)
          (let ((distance (sqrt (float (rd-distance-squared out (rd-reference-solution kept a 3 3 (map 'list #'rational residual))) 1d0))))
            (assert (and (> distance (* beyond (rd:step-norm-term kept))) (<= (rd:step-bound kept) (* within distance))) ()
                    "~A, the premise: the distance ~E is not ~D times beyond the norm term ~E, or the bound ~E is more than ~D times it."
                    label distance beyond (rd:step-norm-term kept) (rd:step-bound kept) within)))))
    (assert (>= measured-cases 12) () "The premise: the measured bound stands in ~D cases of ~D." measured-cases cases)
    (format t "STEP-MEASURED-PASS cases=~D measured=~D loosest-measured-bound-over-distance=~,1E~%" cases measured-cases loosest)))

(defun rd-kept-gram-less (a kept m n bound)
  "The kept rows' Gram matrix less the square of a bound on its diagonal, exactly."
  (let* ((rows (coerce (rd-kept-rows kept m) 'vector)) (r (length rows)) (square (expt (rational bound) 2)))
    (build-matrix r (lambda (p q)
                      (- (loop :for j :below n :sum (* (aref a (aref rows p) j) (aref a (aref rows q) j)))
                         (if (= p q) square 0))))))

(defun rd-proved-holds-p (a kept m n)
  "Whether every singular value of the kept rows exceeds the bound the standing certificate proved, exactly: their
Gram matrix less the bound's square has no eigenvalue that is not positive."
  (multiple-value-bind (positive negative zero) (exact-inertia (rd-kept-gram-less a kept m n (rd:proved-lower-bound kept)))
    (declare (ignore positive))
    (and (= 0 negative) (= 0 zero))))

(defun rd-shown-positive-definite-p (matrix)
  "Whether a symmetric matrix of rationals is shown positive definite, exactly, at the cost of integer products and
no elimination in rationals: for any square X, the matrix is positive definite when X M X^T is, and X M X^T is when
each diagonal entry exceeds the magnitudes of the others in its row. X is the inverse of a Cholesky factor computed
in doubles, rounded to integers over 2^40, so that X M X^T is near the identity; M and X M X^T are then formed in
integers. A false answer says only that this X did not show it."
  (let* ((n (array-dimension matrix 0))
         (denominator (let ((d 1)) (dotimes (p n d) (dotimes (q n) (setf d (lcm d (denominator (aref matrix p q))))))))
         (whole (build-matrix n (lambda (p q) (* denominator (aref matrix p q)))))
         (f (make-array (list n n) :element-type 'double-float))
         (x (make-array (list n n) :element-type 'double-float :initial-element 0d0)))
    (dotimes (p n) (dotimes (q n) (setf (aref f p q) (float (aref matrix p q) 1d0))))
    ;; Cholesky in doubles, in place, lower triangle.
    (dotimes (k n)
      (let ((pivot (- (aref f k k) (loop :for j :below k :sum (expt (aref f k j) 2)))))
        (unless (> pivot 0d0) (return-from rd-shown-positive-definite-p nil))
        (setf (aref f k k) (sqrt pivot))
        (loop :for i :from (1+ k) :below n
              :do (setf (aref f i k) (/ (- (aref f i k) (loop :for j :below k :sum (* (aref f i j) (aref f k j)))) (aref f k k))))))
    ;; Its inverse, a column at a time.
    (dotimes (c n)
      (loop :for i :from c :below n
            :do (setf (aref x i c)
                      (/ (- (if (= i c) 1d0 0d0) (loop :for j :from c :below i :sum (* (aref f i j) (aref x j c)))) (aref f i i)))))
    (let* ((xi (build-matrix n (lambda (p q) (round (* (aref x p q) (expt 2d0 40))))))
           (xm (build-matrix n (lambda (p q) (loop :for s :to p :sum (* (aref xi p s) (aref whole s q)))))))
      (dotimes (p n t)
        (let ((own 0) (others 0))
          (dotimes (q n)
            (let ((entry (loop :for s :to q :sum (* (aref xm p s) (aref xi q s)))))
              (if (= p q) (setf own entry) (incf others (abs entry)))))
          (unless (> own others) (return nil)))))))

(defun rd-rung-ratio (proved scale)
  "The bound proved over the ladder's rung at or just below it, the rungs being an eighth of the scale over powers of
four: 1 where the bound is a rung itself, as the first proof's is, and a little more where the second proof made it."
  (let ((rung (* 0.125d0 scale)))
    (loop :while (> rung proved) :do (setf rung (* 0.25d0 rung)))
    (/ proved rung)))

(defun rd-reach-entries (size s)
  "A matrix of SIZE unit rows and a block of three whose singular values are s, 2 s and 4 s exactly as rationals of
the doubles written: s times the matrix of rows (2, 1, 0), (1, 3, 1), (0, 1, 2), whose eigenvalues are 1, 2 and 4."
  (append (loop :for i :below size :collect (list i i 1))
          (loop :for (p q v) :in '((0 0 2) (0 1 1) (1 0 1) (1 1 3) (1 2 1) (2 1 1) (2 2 2))
                :collect (list (+ size p) (+ size q) (* v s)))))

(defun run-certify-reach-tests ()
  "The certificate's second proof, on the kept rows' Gram matrix, where the first cannot resolve the floor. A
consumer's matrix of 164 rows and 161 columns whose smallest kept singular value is 3.4e-7, 31 times the floor
asked for: 0.23.0 returned CertificateUnresolved. And a family built to sit between the two proofs' reaches, some
of it at and just above a rung of the ladder, where a shift first stops succeeding. Every bound proved is held exactly."
  ;; The consumer's matrix.
  (let* ((case (with-open-file (stream (asdf:system-relative-pathname "coalton-linalg" "tests/kept-floor-case.sexp"))
                 (let ((*read-eval* nil)) (read stream))))
         (m (getf case :rows)) (n (getf case :columns)) (entries (getf case :entries))
         (matrix (csc-from-entries m n entries)) (a (dr-dense m n entries)) (kept (rd:analyze matrix))
         (residual (coerce (getf case :residual) '(simple-array double-float (*))))
         (bounds (zeros 2)) (out (zeros n)))
    (assert (and (= 164 m) (= 161 n) (= 743 (length entries)) (= 164 (length residual))))
    (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros n) (zeros m) bounds)))
    (assert (= 0 (rd-caller:find-code kept matrix (* 1d-6 (aref bounds 1)) 1d-12)))
    (assert (= 161 (rd:kept-count kept)) () "The consumer's matrix: ~D rows kept." (rd:kept-count kept))
    (let ((floor (* 2d-8 (aref bounds 1))))
      (assert (= 0 (rd-caller:certify-code kept (* 2d-8 (aref bounds 0)) floor)) ()
              "The consumer's matrix is not certified at a floor of ~E: the outcome is ~D." floor
              (rd-caller:certify-code kept (* 2d-8 (aref bounds 0)) floor))
      (let ((proved (rd:proved-lower-bound kept)))
        (assert (>= proved floor) () "The bound proved, ~E, is below the floor ~E." proved floor)
        ;; Exactly, by integer products: elimination in rationals takes four minutes at this order.
        (assert (rd-shown-positive-definite-p (rd-kept-gram-less a kept m n proved)) ()
                "The consumer's matrix: no kept singular value is shown to exceed ~E." proved)
        ;; And the same check refuses a bound above the smallest kept singular value, 3.37e-7.
        (assert (not (rd-shown-positive-definite-p (rd-kept-gram-less a kept m n 3.4d-7))) ()
                "The check shows a bound of 3.4e-7, which is above a kept singular value.")
        ;; The second proof made it: it is a rung plus what the estimate of the allowances overshoots, under one
        ;; part in 160 here, and no rung itself. An allowance left out raises it beyond that.
        (let ((ratio (rd-rung-ratio proved 0.25d0)))
          (assert (< 1d0 ratio 1.006d0) () "The bound proved is ~E, ~F of the rung below it." proved ratio))))
    ;; The step that the certificate was wanted for is taken.
    (assert (= 0 (rd-caller:step-code kept residual out)) () "The consumer's step: ~D." (rd-caller:step-code kept residual out))
    (assert (<= 0d0 (rd:step-bound kept) 1d-9) () "The consumer's step: a bound of ~E." (rd:step-bound kept))
    ;; A floor above the smallest kept singular value, 3.37e-7, is not certified.
    (dolist (floor '(4d-7 1d-6))
      (assert (/= 0 (rd-caller:certify-code kept (* 0.99d0 floor) floor)) () "Certified at ~E, above a kept singular value." floor)))
  ;; The family. Its smallest singular value is s; the floor is a tenth of it.
  (let ((cases 0) (second-proof 0) (refused 0))
    (dolist (size '(24 40))
      (dolist (s (append (loop :for j :in '(0 6 13 20) :collect (* 0.125d0 (expt 0.25d0 9) (+ 1d0 (/ j 200d0))))
                         (list 3d-7 1d-6 4d-6 2d-5 1d-4)))
        (let* ((entries (rd-reach-entries size s)) (m (+ size 3)) (matrix (csc-from-entries m m entries))
               (a (dr-dense m m entries)) (kept (rd:analyze matrix)))
          (assert (= 0 (rd-caller:find-code kept matrix 1d-9 1d-12)))
          (assert (= m (rd:kept-count kept)))
          (let ((code (rd-caller:certify-code kept (* 0.1d0 s) (* 0.1d0 s))))
            (incf cases)
            (cond
              ((= 0 code)
               (assert (>= (rd:proved-lower-bound kept) (* 0.1d0 s)))
               (assert (rd-proved-holds-p a kept m m) ()
                       "~D rows, s = ~E: certified with a bound of ~E, which a kept singular value does not exceed." m s
                       (rd:proved-lower-bound kept))
               (when (> (rd-rung-ratio (rd:proved-lower-bound kept) 1d0) 1d0) (incf second-proof)))
              (t (incf refused))))
          ;; Twice the smallest singular value is never certified.
          (assert (/= 0 (rd-caller:certify-code kept (* 2d0 s) (* 2d0 s))) () "~D rows, s = ~E: certified at twice s." m s))))
    (assert (>= second-proof 8) () "The premise: the second proof made the bound in ~D of ~D cases." second-proof cases)
    (format t "CERTIFY-REACH-PASS cases=~D by-the-second-proof=~D not-certified=~D~%" cases second-proof refused)))

(defun rd-inverse-replay (a kept m n)
  "The third proof of the standing certificate, replayed in exact arithmetic from the inverse it used. For any
square X the smallest singular value of the kept rows A is at least the root of 1 - |I - (A^T X)^T (A^T X)| over
the norm of X, so the bound is shown true by three exact comparisons, and each allowance is held to what the
contract says it is. A is the rationals of the matrix's doubles. Returns the names of the relations that fail:
none where the bound proved is true and every figure is what it is said to be."
  (let* ((figures (coalton-linalg/sparse/rank-deficient::inverse-proof-figures kept))
         (inverse (coalton-linalg/sparse/rank-deficient::inverse-proof-factor kept))
         (places (coalton-linalg/sparse/rank-deficient::inverse-proof-places kept))
         (rows (coerce (rd-kept-rows kept m) 'vector)) (r (length rows))
         (failed '()))
    (unless (and (= 10 (length figures)) (= r (length places)) (= (* r r) (length inverse)))
      (return-from rd-inverse-replay (list "the third proof's storage is not of this kept set")))
    (let* ((proved (rational (aref figures 0))) (measured (rational (aref figures 1)))
           (magnitudes (rational (aref figures 2))) (product-rounding (rational (aref figures 3)))
           (gram-rounding (rational (aref figures 4))) (delta (rational (aref figures 5)))
           (inverse-norm (rational (aref figures 6))) (product-squared (rational (aref figures 7)))
           (down (rational (aref figures 8)))
           (u (expt 2 -53))
           ;; The kept rows by columns, divided: for each column the kept rows that have an entry there.
           (columns (make-array n :initial-element '()))
           (longest 0))
      (dotimes (p r)
        (dotimes (j n)
          (let ((v (aref a (aref rows p) j)))
            (unless (= 0 v) (push (cons p (* v down)) (aref columns j))))))
      (dotimes (j n) (setf longest (max longest (length (aref columns j)))))
      (flet ((x (p k) (let ((place (aref places p))) (if (<= place k) (rational (aref inverse (+ place (* k r)))) 0))))
        ;; W = A^T X and |A^T| |X|, exactly, then as integers over one power of two.
        (let* ((w (make-array (list n r))) (inverse-squares 0) (magnitude-squares 0) (scale 1))
          (dotimes (p r) (dotimes (k r) (incf inverse-squares (expt (x p k) 2))))
          (dotimes (i n)
            (dotimes (k r)
              (let ((sum 0) (size 0))
                (dolist (entry (aref columns i))
                  (let ((term (* (cdr entry) (x (car entry) k))))
                    (incf sum term)
                    (incf size (abs term))))
                (setf (aref w i k) sum)
                (setf scale (max scale (denominator sum)))
                (incf magnitude-squares (expt size 2)))))
          (dotimes (i n) (dotimes (k r) (setf (aref w i k) (* scale (aref w i k)))))
          (let ((residual-squares 0) (w-squares 0) (unit (* scale scale)))
            (dotimes (k r)
              (loop :for l :from k :below r
                    :do (let* ((dot (loop :for i :below n :sum (* (the integer (aref w i k)) (the integer (aref w i l)))))
                               (off (if (= k l) (- unit dot) dot)))
                          (when (= k l) (incf w-squares dot))
                          (incf residual-squares (if (= k l) (* off off) (* 2 off off))))))
            (flet ((hold (name truth) (unless truth (push name failed))))
              ;; The three comparisons that make the bound true.
              (hold "delta is at least the norm of I - W^T W" (<= residual-squares (* delta delta unit unit)))
              (hold "the norm of the inverse" (<= inverse-squares (* inverse-norm inverse-norm)))
              (hold "the bound is the root of 1 - delta over the inverse's norm"
                    (and (< delta 1) (<= (* proved proved inverse-norm inverse-norm) (- 1 delta))))
              (hold "the bound in the caller's units" (<= (rational (rd:proved-lower-bound kept)) (/ proved down)))
              ;; The allowances, each against what the contract says it is.
              (let ((rest (- delta measured gram-rounding (* product-rounding product-rounding))))
                (hold "delta takes on the measured norm, both roundings and the product's against the spread"
                      (and (>= rest 0)
                           (>= (* rest rest) (* 4 product-rounding product-rounding (+ 1 measured gram-rounding))))))
              (hold "the product's rounding is gamma of the longest column times the magnitudes"
                    (>= product-rounding (* (/ (* longest u) (- 1 (* longest u))) magnitudes)))
              (hold "the magnitudes' norm"
                    (>= (* magnitudes magnitudes (expt (+ 1 (* 4 longest u)) 2)) magnitude-squares))
              (hold "the Gram matrix's rounding is gamma of the columns times the product's squared norm"
                    (>= gram-rounding (* (/ (* n u) (- 1 (* n u))) product-squared)))
              (hold "the product's squared norm"
                    (let ((excess (- (/ w-squares unit) product-squared (* product-rounding product-rounding))))
                      (or (<= excess 0)
                          (<= (* excess excess) (* 4 product-rounding product-rounding product-squared))))))))))
    (nreverse failed)))

(defun rd-chain-entries (n)
  "N rows in N columns, each 1 on the diagonal and from 2.1 to 2.6 before it. Every row has a column the rows
before it lack, so a search keeps them all, and the smallest singular value falls by about 2.4 a row: no scaling
of rows or columns removes it."
  (append (loop :for i :below n :collect (list i i 1))
          (loop :for i :from 1 :below n :collect (list i (- i 1) (+ 2.1d0 (/ (mod i 3) 4d0))))))

(defun run-certify-inverse-tests ()
  "The certificate's third proof, by an inverse of the kept rows' triangle, where neither of the others resolves the
floor. A consumer's matrix of 164 rows and 161 columns whose 161 kept rows have smallest singular value 2.70e-9,
below the root of a rounding of their size squared: 0.23.1 returned CertificateUnresolved at every floor under it.
And a family of chains, taken to where the third proof's own allowances pass 1. Every bound
proved is replayed exactly, and held by exact inertia where the order allows it."
  ;; The consumer's matrix.
  (let* ((case (with-open-file (stream (asdf:system-relative-pathname "coalton-linalg" "tests/kept-inverse-case.sexp"))
                 (let ((*read-eval* nil)) (read stream))))
         (m (getf case :rows)) (n (getf case :columns)) (entries (getf case :entries))
         (matrix (csc-from-entries m n entries)) (a (dr-dense m n entries)) (kept (rd:analyze matrix))
         (residual (coerce (getf case :residual) '(simple-array double-float (*))))
         (bounds (zeros 2)) (out (zeros n)))
    (assert (and (= 164 m) (= 161 n) (= 743 (length entries)) (= 164 (length residual))))
    (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros n) (zeros m) bounds)))
    (assert (= 0 (rd-caller:find-code kept matrix (* 2d-8 (aref bounds 1)) 1d-12)))
    (assert (= 161 (rd:kept-count kept)) () "The consumer's matrix: ~D rows kept." (rd:kept-count kept))
    (assert (= 0 (rd-caller:proof-code kept)))
    ;; Certified at a floor of 1e-9, by the third proof, with a bound within a thousandth of the smallest kept
    ;; singular value, 2.7044e-9.
    (let ((code (rd-caller:certify-code kept 1d-9 1d-9)))
      (assert (= 0 code) () "The consumer's matrix is not certified at a floor of 1e-9: the outcome is ~D." code))
    (assert (= 3 (rd-caller:proof-code kept)) () "The consumer's matrix: proof ~D made the bound." (rd-caller:proof-code kept))
    (let ((proved (rd:proved-lower-bound kept)))
      (assert (< 2.7017d-9 proved 2.7045d-9) () "The consumer's matrix: a bound of ~E." proved)
      (let ((failed (rd-inverse-replay a kept m n)))
        (assert (null failed) () "The consumer's matrix, a bound of ~E, replayed exactly: ~{~A~^; ~}." proved failed)))
    ;; A step on that certificate is taken, and its bound says what rows this near to dependent give: 0.017, on a
    ;; step of length 0.1.
    (let ((code (rd-caller:step-code kept residual out)))
      (assert (= 0 code) () "The consumer's step: ~D." code))
    (assert (< 0d0 (rd:step-bound kept) 1d0) () "The consumer's step: a bound of ~E." (rd:step-bound kept))
    ;; A floor above the smallest kept singular value is not certified: the consumer's own, 2.05e-8, among them.
    (dolist (floor (list 2.8d-9 (* 2d-8 (aref bounds 1)) 1d-7))
      (assert (/= 0 (rd-caller:certify-code kept (* 0.99d0 floor) floor)) () "Certified at ~E, above a kept singular value." floor)
      (assert (= 0 (rd-caller:proof-code kept))))
    ;; A bound that served is where the next ladder starts, and the third proof is reached again.
    (assert (= 0 (rd-caller:certify-code kept 1d-9 1d-9)))
    (assert (= 0 (rd-caller:reprove-code kept matrix)))
    (assert (= 0 (rd-caller:certify-code kept 2d-9 2d-9)))
    (assert (= 3 (rd-caller:proof-code kept))))
  ;; The family, from where the first proof serves to where the third's own allowances pass 1. Asked at a floor
  ;; below every case, the certificate gives the bound its proof finds; four times that is above the smallest
  ;; singular value, exactly, and is never certified.
  (let ((cases 0) (by-first 0) (by-second 0) (by-third 0) (unresolved 0) (material 0))
    (loop :for n :from 12 :to 46
          :do (let* ((entries (rd-chain-entries n)) (matrix (csc-from-entries n n entries)) (a (dr-dense n n entries))
                     (kept (rd:analyze matrix)))
                ;; Searched at a threshold of zero, which keeps every row: at any threshold above the smallest
                ;; singular value a search takes a row out, since 0.26.0.
                (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
                (assert (= n (rd:kept-count kept)) () "A chain of ~D: ~D rows kept." n (rd:kept-count kept))
                (incf cases)
                (let ((code (rd-caller:certify-code kept 1d-30 1d-30)))
                  (cond
                    ((= 0 code)
                     (let ((proved (rd:proved-lower-bound kept)) (proof (rd-caller:proof-code kept)))
                       (assert (rd-proved-p a kept n proved) ()
                               "A chain of ~D: certified with a bound of ~E, which a kept singular value does not exceed." n proved)
                       (assert (not (rd-proved-p a kept n (* 4d0 proved))) ()
                               "The premise: a chain of ~D has every singular value above ~E." n (* 4d0 proved))
                       (when (= 1 proof) (incf by-first))
                       (when (= 2 proof) (incf by-second))
                       (when (= 3 proof)
                         (incf by-third)
                         (let ((failed (rd-inverse-replay a kept n n)))
                           (assert (null failed) () "A chain of ~D, replayed exactly: ~{~A~^; ~}." n failed))
                         ;; Where the allowances are a twentieth of the whole, the bound is still true.
                         (when (> (aref (coalton-linalg/sparse/rank-deficient::inverse-proof-figures kept) 5) 0.05d0)
                           (incf material)))
                       (assert (/= 0 (rd-caller:certify-code kept (* 4d0 proved) (* 4d0 proved))) ()
                               "A chain of ~D: certified at ~E, above a singular value." n (* 4d0 proved))))
                    (t
                     (assert (= 3 code) () "A chain of ~D: outcome ~D." n code)
                     (incf unresolved))))))
    (assert (>= by-third 15) () "The premise: the third proof made the bound in ~D of ~D cases." by-third cases)
    (assert (>= material 2) () "The premise: the allowances were material in ~D cases." material)
    (assert (>= unresolved 2) () "The premise: ~D cases were beyond the third proof." unresolved)
    ;; Steady state: a reproof and a certificate by the third proof allocate nothing.
    (let* ((entries (rd-chain-entries 30)) (matrix (csc-from-entries 30 30 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
      (assert (= 0 (rd-caller:kept-loop kept matrix 1d-30 1d-30 1)))
      (assert (= 3 (rd-caller:proof-code kept)))
      (allocation-check "kept-rows-inverse-loop" (lambda () (assert (= 0 (rd-caller:kept-loop kept matrix 1d-30 1d-30 1))))))
    (format t "CERTIFY-INVERSE-PASS cases=~D by-the-first-proof=~D by-the-second=~D by-the-third=~D material=~D unresolved=~D~%"
            cases by-first by-second by-third material unresolved)))

(defun rd-largest-entry (kept)
  "The largest magnitude among the entries of every kept vector at kept rows."
  (let ((largest 0d0) (values (rd:multiplier-values kept)))
    (dotimes (p (rd:left-out-count kept) largest)
      (let ((start (rd:multiplier-start kept p)))
        (dotimes (e (rd:multiplier-count kept p))
          (setf largest (max largest (abs (aref values (+ start e))))))))))

(defun rd-left-out (kept)
  (coerce (subseq (rd:left-out-rows kept) 0 (rd:left-out-count kept)) 'list))

(defun rd-vectors-copy (kept)
  "Every kept vector's rows and values as lists, with the rows left out and the bounds: what a search leaves."
  (list (rd-left-out kept)
        (loop :for p :below (rd:left-out-count kept)
              :collect (let ((start (rd:multiplier-start kept p)) (count (rd:multiplier-count kept p)))
                         (list (coerce (subseq (rd:multiplier-rows kept) start (+ start count)) 'list)
                               (coerce (subseq (rd:multiplier-values kept) start (+ start count)) 'list)
                               (rd:residual-bound kept p))))
        (rd:gap-bound kept)))

(defun run-exchange-tests ()
  "Rows left out exchanged for kept rows while a vector's entry exceeds a factor. The search takes rows in order
and can keep a short row where a long one it is nearly a multiple of comes later; the exchange puts the long one in.
Every bound after it is held against exact arithmetic, as a search's are, and with no entry above the factor nothing
changes at all. A consumer's matrix whose kept rows had a smallest singular value 37 times below the matrix's is
certified at the consumer's floor after two exchanges, and not before."
  ;; One exchange. Row 2 is a thousand of row 1, and the search keeps row 1.
  (let* ((entries '((0 0 1) (1 1 1d-3) (2 1 1))) (matrix (csc-from-entries 3 2 entries)) (a (dr-dense 3 2 entries))
         (kept (rd:analyze matrix)))
    ;; No kept set.
    (assert (= 1 (rd-caller:exchange-code kept 2d0)))
    (assert (= 0 (rd:exchange-count kept)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (equal '(2) (rd-left-out kept)) (< (abs (- 1000d0 (rd-largest-entry kept))) 1d-9))
            () "The premise: rows ~S left out, the largest entry ~S." (rd-left-out kept) (rd-largest-entry kept))
    ;; The kept rows' smallest singular value is 0.001: a floor of a half is not certified.
    (assert (/= 0 (rd-caller:certify-code kept 0.5d0 0.5d0)))
    (assert (= 0 (rd-caller:certify-code kept 1d-4 1d-4)))
    ;; A factor that is no factor changes nothing, and neither does one that nothing exceeds.
    (let ((before (rd-vectors-copy kept)) (rows (rd:multiplier-rows kept)) (proved (rd:proved-lower-bound kept)))
      (dolist (factor (list 1.99d0 0d0 -4d0 sb-ext:double-float-positive-infinity (not-a-number)))
        (assert (= 2 (rd-caller:exchange-code kept factor)) () "A factor of ~S: ~D." factor (rd-caller:exchange-code kept factor)))
      (dolist (factor '(1000d0 1d300))
        (assert (= 0 (rd-caller:exchange-code kept factor))))
      (assert (and (equal before (rd-vectors-copy kept)) (eq rows (rd:multiplier-rows kept)) (rd:certified? kept)
                   (= proved (rd:proved-lower-bound kept)) (= 0 (rd:exchange-count kept)))
              () "An exchange that exchanged nothing changed something."))
    (assert (= 0 (rd-caller:exchange-code kept 2d0)))
    (assert (and (= 1 (rd:exchange-count kept)) (equal '(1) (rd-left-out kept)) (= 2 (rd:kept-count kept))
                 (not (rd:certified? kept)) (= -1d0 (rd:proved-lower-bound kept)))
            () "After the exchange: ~D made, rows ~S left out." (rd:exchange-count kept) (rd-left-out kept))
    ;; Row 1 is a thousandth of row 2.
    (assert (and (= 1 (rd:multiplier-count kept 0)) (= 2 (aref (rd:multiplier-rows kept) 0))
                 (< (abs (- -1d-3 (aref (rd:multiplier-values kept) 0))) 1d-15))
            () "The vector after the exchange: row ~D, value ~S." (aref (rd:multiplier-rows kept) 0) (aref (rd:multiplier-values kept) 0))
    (rd-check-bounds "one exchange" kept matrix a 3)
    (assert (<= (rd:gap-bound kept) 1d-13))
    (assert (= 0 (rd-caller:certify-code kept 0.5d0 0.5d0)))
    ;; Asked again there is nothing to exchange, and the count is the search's total.
    (assert (= 0 (rd-caller:exchange-code kept 2d0)))
    (assert (and (= 1 (rd:exchange-count kept)) (rd:certified? kept)))
    ;; A search puts back what a search finds.
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (equal '(2) (rd-left-out kept)) (= 0 (rd:exchange-count kept)))))
  ;; An entry that is the factor exactly does not exceed it. Row 2 is twice row 1.
  (let* ((entries '((0 0 1) (1 1 0.5d0) (2 1 1))) (matrix (csc-from-entries 3 2 entries)) (kept (rd:analyze matrix)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (equal '(2) (rd-left-out kept)) (= 2d0 (rd-largest-entry kept)))
            () "The premise: rows ~S left out, the largest entry ~S." (rd-left-out kept) (rd-largest-entry kept))
    (assert (= 0 (rd-caller:exchange-code kept 2d0)))
    (assert (and (= 0 (rd:exchange-count kept)) (equal '(2) (rd-left-out kept)))
            () "An entry of 2 at a factor of 2: ~D exchanges." (rd:exchange-count kept)))
  ;; Two vectors that hold the row that leaves. Row 3 is a thousand of row 1; row 4 is two thousand of it and row 2.
  ;; The exchange is of row 4 for row 1, and row 3 becomes half of row 4 less half of row 2.
  (let* ((entries '((0 0 1) (1 1 1d-3) (2 2 1) (3 1 1) (4 1 2) (4 2 1))) (matrix (csc-from-entries 5 3 entries))
         (a (dr-dense 5 3 entries)) (kept (rd:analyze matrix)))
    (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
    (assert (and (equal '(3 4) (rd-left-out kept)) (< (abs (- 2000d0 (rd-largest-entry kept))) 1d-9))
            () "The premise: rows ~S left out, the largest entry ~S." (rd-left-out kept) (rd-largest-entry kept))
    (assert (= 0 (rd-caller:exchange-code kept 2d0)))
    (assert (and (= 1 (rd:exchange-count kept)) (equal '(3 1) (rd-left-out kept)) (= 3 (rd:kept-count kept)))
            () "Two vectors: ~D exchanges, rows ~S left out." (rd:exchange-count kept) (rd-left-out kept))
    (let ((vectors (second (rd-vectors-copy kept))))
      (assert (and (equal '((2 4) (2 4)) (mapcar #'first vectors))
                   (every (lambda (got want) (< (abs (- got want)) 1d-15))
                          (append (second (first vectors)) (second (second vectors))) '(0.5d0 -0.5d0 5d-4 -5d-4)))
              () "Two vectors after the exchange: ~S." vectors))
    (rd-check-bounds "two vectors" kept matrix a 5)
    (assert (<= (rd:gap-bound kept) 1d-13) () "Two vectors: a gap bound of ~E." (rd:gap-bound kept))
    ;; What follows a search follows an exchange: a reproof, a certificate, a step, a refresh, a classing.
    (let ((out (zeros 3)) (residual (coerce '(1d0 2d-3 3d0 2d0 7d0) '(simple-array double-float (*)))))
      (assert (= 0 (rd-caller:reprove-code kept matrix)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 0.25d0)))
      (assert (= 0 (rd-caller:step-code kept residual out)))
      ;; The residual is in the range: the step is the kept rows' own, x = -(1, 2, 3).
      (assert (and (< (abs (+ (aref out 0) 1d0)) 1d-12) (< (abs (+ (aref out 1) 2d0)) 1d-12) (< (abs (+ (aref out 2) 3d0)) 1d-12))
              () "The step after an exchange: ~S." out)
      (assert (= 0 (rd-caller:refresh-code kept matrix 1d-9)))
      (assert (= 0 (rd-caller:certify-code kept 1d-9 0.25d0)))
      (assert (= 0 (rd-caller:support-code kept 1d-6))))
    ;; Steady state after an exchange: a reproof and a certificate allocate nothing.
    (allocation-check "kept-rows-exchanged-loop" (lambda () (assert (= 0 (rd-caller:kept-loop kept matrix 1d-9 0.25d0 1))))))
  ;; Matrices of dependent rows with their rows scaled apart by sixteens, so that searches keep short rows.
  (let ((state (sb-ext:seed-random-state 20261130)) (cases 0) (exchanges 0) (changed 0))
    (loop :for (bases columns extras) :in '((3 5 2) (4 6 3) (5 5 4) (6 9 5) (7 10 6))
          :do (dotimes (repeat 8)
                (multiple-value-bind (plain m) (rd-redundant-entries state bases columns extras)
                  (let* ((scales (coerce (loop :repeat m :collect (nth (random 3 state) '(1d0 0.0625d0 16d0))) 'vector))
                         (entries (loop :for (i j v) :in plain :collect (list i j (* v (aref scales i)))))
                         (label (format nil "scaled ~D+~D rows by ~D #~D" bases extras columns repeat))
                         (matrix (csc-from-entries m columns entries)) (a (dr-dense m columns entries))
                         (kept (rd:analyze matrix)) (rank (dr-rank a)))
                    (incf cases)
                    ;; The search resolves a millionth of the rows' size, and the rows are up to a hundred long.
                    (assert (= 0 (rd-caller:find-code kept matrix 1d-3 1d-12)))
                    (assert (= rank (rd:kept-count kept)) () "~A: the search kept ~D rows of rank ~D." label (rd:kept-count kept) rank)
                    (let ((before (rd-left-out kept)))
                      (assert (= 0 (rd-caller:exchange-code kept 2d0)) () "~A: the exchange gave ~D." label
                              (rd-caller:exchange-code kept 2d0))
                      (incf exchanges (rd:exchange-count kept))
                      (unless (equal before (rd-left-out kept)) (incf changed))
                      (assert (eq (= 0 (rd:exchange-count kept)) (equal before (rd-left-out kept)))))
                    ;; The kept count is the rank still, the kept rows are independent, exactly, no entry
                    ;; exceeds the factor, and every bound holds.
                    (assert (and (= rank (rd:kept-count kept)) (= (- m rank) (rd:left-out-count kept))))
                    (assert (= rank (dr-rank (dr-rows a (rd-kept-rows kept m)))) () "~A: the kept rows are dependent." label)
                    (assert (<= (rd-largest-entry kept) 2d0) () "~A: an entry of ~E stands." label (rd-largest-entry kept))
                    (dotimes (p (rd:left-out-count kept))
                      (let ((start (rd:multiplier-start kept p)))
                        (dotimes (e (rd:multiplier-count kept p))
                          (assert (not (member (aref (rd:multiplier-rows kept) (+ start e)) (rd-left-out kept))) ()
                                  "~A: a vector holds a row left out." label))))
                    (rd-check-bounds label kept matrix a m)
                    (assert (<= (rd:gap-bound kept) 1d-9) () "~A: the gap bound is ~E." label (rd:gap-bound kept))))))
    (assert (>= changed 15) () "The premise: ~D of ~D matrices had rows exchanged." changed cases)
    ;; The consumer's matrix.
    (let* ((case (with-open-file (stream (asdf:system-relative-pathname "coalton-linalg" "tests/kept-inverse-case.sexp"))
                   (let ((*read-eval* nil)) (read stream))))
           (m (getf case :rows)) (n (getf case :columns)) (entries (getf case :entries))
           (matrix (csc-from-entries m n entries)) (a (dr-dense m n entries)) (kept (rd:analyze matrix))
           (residual (coerce (getf case :residual) '(simple-array double-float (*))))
           (bounds (zeros 2)) (out (zeros n)))
      (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros n) (zeros m) bounds)))
      (let ((threshold (* 2d-8 (aref bounds 1))) (lower (* 2d-8 (aref bounds 0))) (upper (* 2d-8 (aref bounds 1))))
        (assert (= 0 (rd-caller:find-code kept matrix threshold 1d-12)))
        (assert (and (= 161 (rd:kept-count kept)) (equal '(109 9 37) (rd-left-out kept))))
        (assert (> (rd-largest-entry kept) 2d4) () "The premise: the largest entry is ~E." (rd-largest-entry kept))
        ;; Before: the floor is above the kept rows' smallest singular value, 2.70e-9, and since 0.26.0 the
        ;; certificate says so by name where it said that it could not resolve the floor.
        (assert (= 2 (rd-caller:certify-code kept lower upper)))
        (assert (< 2.70d-9 (rd:least-singular-lower-bound kept) (rd:least-singular-upper-bound kept) 2.71d-9))
        (assert (= 0 (rd-caller:exchange-code kept 2d0)))
        (assert (and (= 2 (rd:exchange-count kept)) (= 161 (rd:kept-count kept)) (equal '(36 9 163) (rd-left-out kept)))
                () "The consumer's matrix: ~D exchanges, rows ~S left out." (rd:exchange-count kept) (rd-left-out kept))
        (assert (<= (rd-largest-entry kept) 2d0))
        (rd-check-bounds "the consumer's matrix, exchanged" kept matrix a m)
        ;; After: certified at the consumer's floor, with a bound near the matrix's own 161st singular value,
        ;; 9.89e-8, and replayed exactly.
        (let ((code (rd-caller:certify-code kept lower upper)))
          (assert (= 0 code) () "The consumer's matrix after the exchange: the outcome is ~D." code))
        (assert (= 3 (rd-caller:proof-code kept)))
        (assert (< 9.7d-8 (rd:proved-lower-bound kept) 9.9d-8) () "The consumer's matrix after the exchange: a bound of ~E."
                (rd:proved-lower-bound kept))
        (let ((failed (rd-inverse-replay a kept m n)))
          (assert (null failed) () "The consumer's matrix after the exchange, replayed exactly: ~{~A~^; ~}." failed))
        ;; And the step is taken, within the consumer's gate: its bound times the largest singular value's
        ;; upper bound is under 7.8e-11.
        (let ((code (rd-caller:step-code kept residual out)))
          (assert (= 0 code) () "The consumer's step after the exchange: ~D." code))
        (assert (<= (* (aref bounds 1) (rd:step-bound kept)) 7.8d-11) () "The consumer's step after the exchange: a bound of ~E."
                (rd:step-bound kept))
        (format t "EXCHANGE-CASE proved=~E step-bound=~E solve-bound=~E measured=~S gate=~E~%" (rd:proved-lower-bound kept)
                (rd:step-bound kept) (rd:step-solve-bound kept) (rd:step-bound-measured? kept) (* (aref bounds 1) (rd:step-bound kept)))
        ;; A search again is the search's own set again.
        (assert (= 0 (rd-caller:find-code kept matrix threshold 1d-12)))
        (assert (and (equal '(109 9 37) (rd-left-out kept)) (= 0 (rd:exchange-count kept))))))
    ;; An exchange whose new kept set exceeds the handle's entry budget leaves no kept set standing.
    (let* ((entries (list (list 0 0 1d0) (list 1 1 1d0) (list 2 2 1d0)
                          (list 3 0 8d0) (list 3 1 1d-10) (list 3 2 1d-10)))
           (matrix (csc-from-entries 4 3 entries))
           (kept (rd:analyze-with-limit matrix 9)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-6 1d-12)))
      (assert (handler-case (progn (rd:exchange-kept-rows! kept 2d0) nil)
                (coalton-linalg/errors:linalgerror () t)))
      (assert (and (not (rd:kept-found? kept)) (= 0 (rd:kept-count kept)) (= -1d0 (rd:gap-bound kept)))))
    (format t "EXCHANGE-PASS cases=~D changed=~D exchanges=~D~%" cases changed exchanges)))

(defun rd-rank-above (a threshold)
  "How many singular values of a matrix of rationals exceed THRESHOLD, exactly: the positive eigenvalues of its Gram
matrix less the threshold's square."
  (values (exact-inertia (dr-gram-shifted a (expt (rational threshold) 2)))))

(defun rd-upper-replay (a kept m n)
  "The upper bound of the latest certificate's third proof, replayed in exact arithmetic from the vector it was
measured with: the smallest singular value of the kept rows A is at most |A^T z| over |z| for any z. Returns the
names of the relations that fail."
  (let* ((figures (coalton-linalg/sparse/rank-deficient::inverse-proof-figures kept))
         (work (coalton-linalg/sparse/rank-deficient::inverse-proof-vector kept))
         (places (coalton-linalg/sparse/rank-deficient::inverse-proof-places kept))
         (rows (coerce (rd-kept-rows kept m) 'vector)) (r (length rows)) (failed '()))
    (unless (and (= 10 (length figures)) (= r (length places)) (= (* 2 r) (length work)))
      (return-from rd-upper-replay (list "the third proof's storage is not of this kept set")))
    (let* ((upper (rational (aref figures 9))) (down (rational (aref figures 8)))
           (z (make-array r)) (norm 0) (product 0))
      (dotimes (p r) (setf (aref z p) (rational (aref work (aref places p)))) (incf norm (expt (aref z p) 2)))
      (dotimes (j n)
        (incf product (expt (loop :for p :below r :sum (* (aref a (aref rows p) j) down (aref z p))) 2)))
      (flet ((hold (name truth) (unless truth (push name failed))))
        (hold "the vector is not zero" (> norm 0))
        (hold "the upper bound is at least the quotient" (<= product (* upper upper norm)))
        (hold "the upper bound in the caller's units"
              (>= (rational (rd:least-singular-upper-bound kept)) (/ upper down)))
        (hold "the lower bound is not above the upper"
              (<= (rd:least-singular-lower-bound kept) (rd:least-singular-upper-bound kept)))))
    (nreverse failed)))

(defun rd-read-case (name)
  (with-open-file (stream (asdf:system-relative-pathname "coalton-linalg" (format nil "tests/~A.sexp" name)))
    (let ((*read-eval* nil)) (read stream))))

(defun rd-no-vector-holds-a-row-left-out-p (kept)
  (let ((out (rd-left-out kept)))
    (dotimes (p (rd:left-out-count kept) t)
      (let ((start (rd:multiplier-start kept p)))
        (dotimes (e (rd:multiplier-count kept p))
          (when (member (aref (rd:multiplier-rows kept) (+ start e)) out) (return-from rd-no-vector-holds-a-row-left-out-p nil)))))))

(defun run-kept-reduction-tests ()
  "The rows a search takes out after its own. A search keeps a row that is far enough from the rows kept before it,
by distances it squares; so it can keep a row that depends on the others, below what the squares resolve, and it can
keep rows that each clear the threshold while together they have a singular value below it. Where taking the row
nearest the others out leaves a gap bound at most the threshold, the matrix has no more singular values above the
threshold than the rows that remain, and the search takes it out. Where it does not, the search's set stands and the
certificate says what the kept rows' smallest singular value is. Six matrices a consumer measured, and chains whose
rank at a threshold is counted exactly."
  ;; Chains: every row is at distance 1 or more from the rows before it, and the singular values fall by 2.4 a row.
  (let ((cases 0) (reduced 0) (rows-taken 0))
    (loop :for n :from 8 :to 20
          :do (dolist (threshold '(1d-3 3d-5))
                (let* ((entries (rd-chain-entries n)) (matrix (csc-from-entries n n entries)) (a (dr-dense n n entries))
                       (kept (rd:analyze matrix)) (rank (rd-rank-above a threshold))
                       (label (format nil "a chain of ~D at ~E" n threshold)))
                  (incf cases)
                  (assert (= 0 (rd:reduction-count kept)))
                  (assert (= 0 (rd-caller:find-code kept matrix threshold 1d-12)))
                  (when (plusp (rd:reduction-count kept)) (incf reduced) (incf rows-taken (rd:reduction-count kept)))
                  (assert (= n (+ (rd:kept-count kept) (rd:reduction-count kept))) ()
                          "~A: ~D kept and ~D taken out." label (rd:kept-count kept) (rd:reduction-count kept))
                  ;; Never fewer than the rank: a row is taken out only where the gap bound stays at the threshold.
                  (assert (>= (rd:kept-count kept) rank) () "~A: ~D rows kept, and the rank is ~D." label (rd:kept-count kept) rank)
                  (assert (<= (rd:gap-bound kept) threshold) () "~A: a gap bound of ~E." label (rd:gap-bound kept))
                  (assert (rd-no-vector-holds-a-row-left-out-p kept) () "~A: a vector holds a row left out." label)
                  (rd-check-bounds label kept matrix a n)
                  ;; Where the certificate is issued at the threshold the kept count is the rank, exactly.
                  (let ((code (rd-caller:certify-code kept threshold threshold)))
                    (cond
                      ((= 0 code)
                       (assert (= rank (rd:kept-count kept)) () "~A: certified with ~D rows, and the rank is ~D." label
                               (rd:kept-count kept) rank)
                       (assert (rd-proved-p a kept n (rd:proved-lower-bound kept))))
                      (t
                       ;; Not certified: the kept rows have a singular value the threshold is not below, exactly,
                       ;; where the certificate says so by name.
                       (when (= 2 code)
                         (assert (not (rd-proved-p a kept n threshold)) () "~A: refused, and every singular value exceeds the threshold." label))))
                    ;; Whatever the outcome, what the third proof measured brackets the smallest singular value.
                    (when (>= (rd:least-singular-upper-bound kept) 0d0)
                      (let ((failed (rd-upper-replay a kept n n)))
                        (assert (null failed) () "~A, the upper bound replayed exactly: ~{~A~^; ~}." label failed))
                      (when (< (rd:least-singular-upper-bound kept) sb-ext:double-float-positive-infinity)
                        (assert (not (rd-proved-p a kept n (rd:least-singular-upper-bound kept))) ()
                                "~A: every kept singular value exceeds the upper bound ~E." label
                                (rd:least-singular-upper-bound kept)))
                      (when (plusp (rd:least-singular-lower-bound kept))
                        (assert (rd-proved-p a kept n (rd:least-singular-lower-bound kept))))))
                  ;; A threshold of zero takes nothing out, as before.
                  (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
                  (assert (and (= n (rd:kept-count kept)) (= 0 (rd:reduction-count kept)))))))
    (assert (>= reduced 15) () "The premise: ~D of ~D chains had rows taken out." reduced cases)
    ;; Two chains side by side have two singular values below the threshold, and two rows are taken out, one at
    ;; a time; three have three.
    (dolist (sizes '((12 14) (10 13 16)))
      (let* ((n (reduce #'+ sizes))
             (entries (let ((offset 0) (all '()))
                        (dolist (size sizes all)
                          (setf all (append all (loop :for (i j v) :in (rd-chain-entries size) :collect (list (+ i offset) (+ j offset) v))))
                          (incf offset size))))
             (matrix (csc-from-entries n n entries)) (a (dr-dense n n entries)) (kept (rd:analyze matrix))
             (rank (rd-rank-above a 1d-3)) (label (format nil "chains of ~S" sizes)))
        (assert (= rank (- n (length sizes))) () "The premise: ~A has rank ~D at the threshold." label rank)
        (assert (= 0 (rd-caller:find-code kept matrix 1d-3 1d-12)))
        (assert (and (= (length sizes) (rd:reduction-count kept)) (= rank (rd:kept-count kept))) ()
                "~A: ~D rows taken out, ~D kept." label (rd:reduction-count kept) (rd:kept-count kept))
        (assert (and (<= (rd:gap-bound kept) 1d-3) (rd-no-vector-holds-a-row-left-out-p kept)))
        (rd-check-bounds label kept matrix a n)
        (assert (= 0 (rd-caller:certify-code kept 1d-3 1d-3)))
        (assert (rd-proved-p a kept n (rd:proved-lower-bound kept)))))
    ;; Steady state on a reduced set: a reproof and a certificate allocate nothing.
    (let* ((entries (rd-chain-entries 12)) (matrix (csc-from-entries 12 12 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-3 1d-12)))
      (assert (plusp (rd:reduction-count kept)))
      (assert (= 0 (rd-caller:kept-loop kept matrix 1d-3 1d-3 1)))
      (allocation-check "kept-rows-reduced-loop" (lambda () (assert (= 0 (rd-caller:kept-loop kept matrix 1d-3 1d-3 1))))))
    ;; The consumer's matrices. FLOOR is relative to the largest singular value's bounds; the gate is on the step's
    ;; bound times the upper of them.
    (flet ((run (name relative exchange)
             (let* ((case (rd-read-case name)) (m (getf case :rows)) (n (getf case :columns)) (entries (getf case :entries))
                    (matrix (csc-from-entries m n entries)) (a (dr-dense m n entries)) (kept (rd:analyze matrix))
                    (residual (coerce (getf case :residual) '(simple-array double-float (*))))
                    (bounds (zeros 2)) (out (zeros n)))
               (assert (= 0 (rd-caller:bounds-code matrix 30 (zeros n) (zeros m) bounds)))
               (let ((lower (* relative (aref bounds 0))) (upper (* relative (aref bounds 1))))
                 (assert (= 0 (rd-caller:find-code kept matrix upper 1d-12)))
                 (assert (<= (rd:kept-count kept) n) () "~A: ~D rows kept of ~D columns." name (rd:kept-count kept) n)
                 (let ((taken (rd:reduction-count kept)))
                   (assert (rd-no-vector-holds-a-row-left-out-p kept))
                   (rd-check-bounds name kept matrix a m)
                   (when exchange (assert (= 0 (rd-caller:exchange-code kept 2d0))))
                   (let* ((code (rd-caller:certify-code kept lower upper))
                          (step (if (= 0 code) (rd-caller:step-code kept residual out) -1)))
                     (when (= 3 (rd-caller:proof-code kept))
                       (let ((failed (rd-inverse-replay a kept m n)))
                         (assert (null failed) () "~A, replayed exactly: ~{~A~^; ~}." name failed)))
                     (when (>= (rd:least-singular-upper-bound kept) 0d0)
                       (let ((failed (rd-upper-replay a kept m n)))
                         (assert (null failed) () "~A, the upper bound replayed exactly: ~{~A~^; ~}." name failed)))
                     (list :kept (rd:kept-count kept) :taken taken :code code :proof (rd-caller:proof-code kept)
                           :gap (/ (rd:gap-bound kept) upper)
                           :low (/ (rd:least-singular-lower-bound kept) upper) :high (/ (rd:least-singular-upper-bound kept) upper)
                           :step step :gate (if (= 0 step) (* (aref bounds 1) (rd:step-bound kept)) -1d0))))))))
      ;; A dependent row kept below what the squares resolve, 162 rows of 161 columns: taken out, and then certified
      ;; and stepped within the gate.
      (let ((got (run "kept-stop-11" 2d-8 nil)))
        (assert (and (= 161 (getf got :kept)) (= 1 (getf got :taken)) (= 0 (getf got :code)) (= 0 (getf got :step))
                     (<= (getf got :gate) 7.8125d-11))
                () "The consumer's eleventh: ~S." got))
      (let ((got (run "kept-stop-12" 2d-8 t)))
        (assert (and (= 161 (getf got :kept)) (= 1 (getf got :taken)) (= 0 (getf got :code)) (= 0 (getf got :step))
                     (<= (getf got :gate) 7.8125d-11))
                () "The consumer's twelfth, exchanged: ~S." got))
      ;; A singular value just below the floor and nothing provable about it by leaving a row out: with the nearest
      ;; row out the gap bound would be above the floor. The search's set stands, and the certificate says, by name
      ;; and with both bounds within a hundredth of each other, that a kept singular value is under the floor.
      (let ((got (run "kept-stop-14" 2d-8 t)))
        (assert (and (= 161 (getf got :kept)) (= 0 (getf got :taken)) (= 2 (getf got :code))
                     (< 0.76d0 (getf got :low) (getf got :high) 0.78d0) (< (getf got :high) (* 1.01d0 (getf got :low))))
                () "The consumer's fourteenth, exchanged: ~S." got))
      (let ((got (run "kept-stop-17" 2d-8 t)))
        (assert (and (= 161 (getf got :kept)) (= 0 (getf got :taken)) (= 2 (getf got :code))
                     (< 0.7d0 (getf got :low) (getf got :high) 0.85d0))
                () "The consumer's seventeenth, exchanged: ~S." got))
      ;; A gap bound just under the floor and kept rows just over it: certified, and the step's bound says how far a
      ;; step on rows that near the floor is from the truncated matrix's.
      (let ((got (run "kept-stop-16" 2d-8 t)))
        (assert (and (= 160 (getf got :kept)) (= 0 (getf got :taken)) (= 0 (getf got :code)) (= 3 (getf got :proof))
                     (< 0.9d0 (getf got :gap) 1d0) (< 1.6d0 (getf got :low) (getf got :high) 1.63d0)
                     (= 0 (getf got :step)) (< 1d-6 (getf got :gate) 1d-1))
                () "The consumer's sixteenth, exchanged: ~S." got))
      ;; Rows that each clear the threshold and together do not: one taken out, 158 kept, certified.
      (let ((got (run "kept-reading-case" 1d-6 nil)))
        (assert (and (= 158 (getf got :kept)) (= 1 (getf got :taken)) (= 0 (getf got :code)) (< (getf got :gap) 0.1d0))
                () "The consumer's reading: ~S." got))
      ;; The matrix of Batch 24: the count is right and the rows are poorly conditioned, which is the exchange's
      ;; matter. Nothing is taken out.
      (let ((got (run "kept-inverse-case" 2d-8 nil)))
        (assert (and (= 161 (getf got :kept)) (= 0 (getf got :taken))) () "The matrix of Batch 24: ~S." got)))
    ;; A drop tolerance that leaves the proved gap bound with the candidate out above the threshold keeps the row.
    (let* ((entries (rd-chain-entries 12)) (matrix (csc-from-entries 12 12 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 1d-3 0.5d0)))
      (assert (and (= 12 (rd:kept-count kept)) (= 0 (rd:reduction-count kept)) (<= (rd:gap-bound kept) 1d-3)))
      ;; The row put back is a kept row again in everything that follows: the certificate's bound is true of all
      ;; twelve rows, exactly, and a step on a residual in their range is their own solution, -(1, ..., 12).
      (let* ((a (dr-dense 12 12 entries)) (out (zeros 12))
             (residual (coerce (loop :for i :below 12 :collect (float (loop :for j :below 12 :sum (* (aref a i j) (+ j 1))) 1d0))
                               '(simple-array double-float (*)))))
        (assert (null (rd-left-out kept)))
        (rd-check-bounds "a row put back" kept matrix a 12)
        (assert (= 0 (rd-caller:certify-code kept 1d-6 1d-6)))
        (assert (rd-proved-p a kept 12 (rd:proved-lower-bound kept)) () "A row put back: the bound ~E is not true."
                (rd:proved-lower-bound kept))
        (assert (= 0 (rd-caller:step-code kept residual out)))
        (assert (<= 0d0 (rd:step-bound kept) 1d-8) () "A row put back: a step bound of ~E." (rd:step-bound kept))
        (dotimes (j 12)
          (assert (< (abs (+ (aref out j) j 1)) 1d-6) () "A row put back: the step's entry ~D is ~S." j (aref out j)))))
    ;; An inverse entry whose square overflows in candidate! still scales to the true multipliers and distance.
    (let* ((a (scale-float 1d0 -200)) (b (scale-float 1d0 -520)) (threshold (scale-float 1d0 -240))
           (entries (list (list 0 0 1d0) (list 0 1 1d0) (list 0 2 1d0)
                          (list 1 0 1d0)
                          (list 2 0 (* 2d0 a)) (list 2 1 a) (list 2 2 a) (list 2 3 b)))
           (matrix (csc-from-entries 3 4 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix threshold 1d-12)))
      (assert (and (= 2 (rd:kept-count kept)) (= 1 (rd:reduction-count kept))
                   (= 2 (rd:multiplier-count kept 0)) (<= (rd:gap-bound kept) threshold))))
    ;; A triangle inverse with entries above 2^256 does not overflow the power method of least-upper!.
    (let* ((c (scale-float 1d0 20))
           (entries (append (loop :for i :below 27 :collect (list i i (scale-float 1d0 (- (* 2 i)))))
                            (loop :for i :from 1 :below 27 :collect (list i (- i 1) (* c (scale-float 1d0 (- (* 2 i))))))))
           (matrix (csc-from-entries 27 27 entries)) (kept (rd:analyze matrix)))
      (assert (= 0 (rd-caller:find-code kept matrix 0d0 1d-12)))
      (assert (= 2 (rd-caller:certify-code kept 1d-10 1d-10)))
      (assert (< 0d0 (rd:least-singular-upper-bound kept) 1d-10)))
    ;; A bound the third proof made is kept for the next certificate of the same kept rows and values, and for no
    ;; others: asked twice it is the same number, and after a reproof for other values it is a bound of those,
    ;; exactly. The second matrix's smallest singular value is far below the first's.
    (flet ((chain (before) (append (loop :for i :below 24 :collect (list i i 1))
                                   (loop :for i :from 1 :below 24 :collect (list i (- i 1) before)))))
      (let* ((first-matrix (csc-from-entries 24 24 (chain 2.5d0))) (other (chain 3d0))
             (other-matrix (csc-from-entries 24 24 other)) (b (dr-dense 24 24 other)) (kept (rd:analyze first-matrix)))
        (assert (= 0 (rd-caller:find-code kept first-matrix 0d0 1d-12)))
        (assert (= 0 (rd-caller:certify-code kept 1d-30 1d-30)))
        (assert (= 3 (rd-caller:proof-code kept)))
        (let ((first (rd:proved-lower-bound kept)))
          (assert (= 0 (rd-caller:certify-code kept 1d-30 1d-30)))
          (assert (= first (rd:proved-lower-bound kept)) () "Asked twice of the same values: ~E, then ~E." first
                  (rd:proved-lower-bound kept))
          (assert (= 0 (rd-caller:reprove-code kept other-matrix)))
          (assert (= 0 (rd-caller:certify-code kept 1d-30 1d-30)))
          (assert (= 3 (rd-caller:proof-code kept)))
          (assert (rd-proved-p b kept 24 (rd:proved-lower-bound kept)) ()
                  "After a reproof for other values the bound is ~E, which is not true of them; it was ~E of the first."
                  (rd:proved-lower-bound kept) first)
          (assert (< (rd:proved-lower-bound kept) (* 0.1d0 first)) ()
                  "The premise: the other values' bound, ~E, is far below the first's, ~E." (rd:proved-lower-bound kept) first))))
    (format t "KEPT-REDUCTION-PASS chains=~D reduced=~D rows-taken=~D~%" cases reduced rows-taken)))

(defun run-rank-deficient-tests ()
  (run-rank-deficient-exact-tests)
  (run-rank-deficient-reprove-tests)
  (run-rank-deficient-scale-tests)
  (run-singular-bounds-tests)
  (run-rank-deficient-outcome-tests)
  (run-step-tests)
  (run-refresh-tests)
  (run-support-tests)
  (run-certify-floor-tests)
  (run-subnormal-singular-bounds-tests)
  (run-support-held-tests)
  (run-support-order-tests)
  (run-support-distance-tests)
  (run-step-truncation-tests)
  (run-step-measured-tests)
  (run-certify-reach-tests)
  (run-certify-inverse-tests)
  (run-exchange-tests)
  (run-kept-reduction-tests)
  (run-rank-deficient-encapsulation-tests)
  (format t "RANK-DEFICIENT-TESTS-PASS~%"))
