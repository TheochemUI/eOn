`safe_dot` and `blue_norm2` are public wrappers in `eonc::safemath`.
`safe_dot` returns a quiet NaN when the two matrices have different shapes.
An empty dot or norm is 0.
A build linked to rgsafemath calls `rgsafemath_dot2` and `rgsafemath_blue_norm2` for contiguous `double` data.
