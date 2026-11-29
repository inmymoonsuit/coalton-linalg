;;;; public-packages.sexp against the sources and the documents. A consumer's own checks read that file to know which
;;;; packages they may use, so it is held to what the sources define, to the system's version, and to the README's
;;;; table and the interface reference, which say the same thing to a reader. Three packages that export names to
;;;; their siblings are internal by decision and not by their path, which is why the list is data and not derived.

(in-package #:coalton-linalg/tests)

(defun packages-in-sources ()
  "The packages the library's sources define, as a sorted list of (name exports-p)."
  (let ((found '()) (root (asdf:system-source-directory "coalton-linalg")))
    (dolist (path (append (directory (merge-pathnames "src/*.ct" root)) (directory (merge-pathnames "src/*/*.ct" root))))
      (let* ((text (uiop:read-file-string path :external-format :utf-8))
             (opening (search "(cl:defpackage #:" text))
             (start (+ opening (length "(cl:defpackage #:")))
             (name (subseq text start (position-if #'alias-whitespace-p text :start start)))
             (form (alias-balanced text opening)))
        (push (list name (and (search "(:export" form) t)) found)))
    (sort found #'string< :key #'first)))

(defun packages-named-in (relative-path prefix suffix)
  "The package names a document gives between PREFIX and SUFFIX at the start of a line, sorted."
  (let ((names '()))
    (with-open-file (stream (merge-pathnames relative-path (asdf:system-source-directory "coalton-linalg"))
                            :external-format :utf-8)
      (loop :for line := (read-line stream nil) :while line
            :do (let ((line (string-right-trim '(#\Return) line)))
                  (when (and (>= (length line) (length prefix)) (string= prefix line :end2 (length prefix)))
                    (let* ((start (length prefix))
                           (end (if (string= suffix "") (length line) (search suffix line :start2 start))))
                      (when (and end (eql start (search "coalton-linalg/" line :start2 start :end2 end)))
                        (push (string-right-trim " " (subseq line start end)) names)))))))
    (sort names #'string<)))

(defun packages-faults (listed found)
  "Every way the list and the sources disagree, as readable items; none when they agree."
  (let ((public (getf listed :public)) (internal (getf listed :internal)) (faults '()))
    (dolist (entry found)
      (let* ((name (first entry)) (times (+ (count name public :test #'string=) (count name internal :test #'string=))))
        (unless (= times 1) (push (list name :listed times :times) faults))
        (when (and (search "/internal/" name) (member name public :test #'string=))
          (push (list name :is-under-internal-and-listed-public) faults))
        (when (and (member name public :test #'string=) (not (second entry)))
          (push (list name :is-listed-public-and-exports-nothing) faults))))
    (dolist (name (append public internal))
      (unless (member name found :test #'string= :key #'first) (push (list name :is-listed-and-not-in-the-sources) faults)))
    (nreverse faults)))

(defun run-package-tests ()
  (let* ((root (asdf:system-source-directory "coalton-linalg"))
         (listed (with-open-file (stream (merge-pathnames "public-packages.sexp" root) :external-format :utf-8)
                   (let ((*read-eval* nil)) (read stream))))
         (found (packages-in-sources))
         (public (sort (copy-list (getf listed :public)) #'string<))
         (version (asdf:component-version (asdf:find-system "coalton-linalg"))))
    (assert (equal (getf listed :library) "coalton-linalg"))
    (assert (equal (getf listed :version) version) ()
            "public-packages.sexp is of version ~S and the system of ~S." (getf listed :version) version)
    (assert (null (packages-faults listed found)) ()
            "public-packages.sexp and the sources differ: ~S." (packages-faults listed found))
    ;; Every listed package exists once the library is loaded, and a public one has an external symbol.
    (dolist (name (append (getf listed :public) (getf listed :internal)))
      (assert (find-package (string-upcase name)) () "The package ~A is not defined." name))
    (dolist (name (getf listed :public))
      (assert (do-external-symbols (symbol (find-package (string-upcase name)) nil) (return t)) ()
              "The public package ~A exports nothing." name))
    ;; The two documents that list the public packages for a reader list these and no other.
    (let ((table (packages-named-in "README.md" "| `" "`"))
          (reference (packages-named-in "docs/api.md" "## " "")))
      (assert (equal table public) () "The README's table lists ~S and public-packages.sexp ~S." table public)
      (assert (equal reference public) ()
              "The interface reference has sections for ~S and public-packages.sexp lists ~S." reference public))
    ;; Controls: a package left out, one listed twice, an internal path listed public, and a name the sources lack
    ;; are each found.
    (let ((names (mapcar #'first found)))
      (assert (packages-faults (list :public (rest names) :internal '()) found))
      (assert (packages-faults (list :public names :internal (list (first names))) found))
      (assert (find :is-under-internal-and-listed-public (packages-faults (list :public names :internal '()) found) :key #'second))
      (assert (find :is-listed-and-not-in-the-sources
                    (packages-faults (list :public (cons "coalton-linalg/absent" names) :internal '()) found) :key #'second)))
    (format t "PUBLIC-PACKAGES-PASS public=~D internal=~D~%" (length (getf listed :public)) (length (getf listed :internal)))))
