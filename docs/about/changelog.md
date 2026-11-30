# Changelog

```{note}
This changelog is a placeholder. Populate it per release — newest entries first.
```

## Unreleased

- Custom constraints work with every optimization method, in two kinds: per point
  (`add_point_constraint`, evaluated at every sample) and global (`add_global_constraint`,
  evaluated once per trajectory). `add_constraint` is kept as a deprecated alias of
  `add_global_constraint`; the `extra_constraints` / `n_extra_constraints` fields are renamed
  `global_constraints` / `n_global_constraints`.
- **Behaviour change:** during the solve every custom constraint value, including those
  registered with `add_constraint`, is shifted up by `success_tolerance`, so a successful solve
  has every value `<= 0`. Values that are not normalized get a margin of `success_tolerance` in
  their own units, and a constraint satisfiable only at its boundary no longer succeeds. See
  the constraints guide.
- Custom objectives can provide an analytical gradient (`add_custom_objective_with_gradient`).
- Initial public documentation site (Sphinx + Doxygen/Breathe + Python autodoc).
