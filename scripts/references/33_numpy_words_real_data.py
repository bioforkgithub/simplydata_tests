"""Reference values for notebooks/33_numpy_words_real_data.ipynb: the NumPy-side words and options simplydata added
from 6 December 2026 (simplydata PR #113 "NumPy gaps", PR #120 "kind columns" and PR #122 "netCDF kept on disk with
empty_values="), each on real, published data.

Certified first: NIST StRD PiDigits (mean) and Michelso (mean). Elsewhere base R is run once on the same data (weighted
means, sliding sums, place-by-place comparisons, reshaping, bins, matrix products, ranges, rounding, writing in another
base), and where the answer belongs to NumPy or xarray themselves (the kind of numbers a file holds, its limits, the
bytes it takes) NumPy or xarray is called directly. Data: the stored files of data/ (NIST StRD, AirPassengers, iris,
mtcars) and R's airquality, read from the installed R package at run time.

The script also writes the files the notebook reads: CSV copies of the NIST problems, NumPy .npy/.npz files and netCDF
files (references/data/33_numpy_words_real_data/, not kept in the repository).
"""

import calendar

import numpy as np
import pandas as pd

from _tools import References, load_csv, r_available, r_dataset, r_run, read_nist, rman

NB = "33_numpy_words_real_data"
refs = References(NB)
HAS_R = r_available()
SAME = 1e-10      # deterministic double arithmetic; only the order of the sums may differ
EXACT = 0.0       # whole numbers, counts, yes/no, constants of a kind, bytes, text
NIST_UNIV = "https://www.itl.nist.gov/div898/strd/univ/data/{name}.dat"
NUMPY = "https://numpy.org/doc/stable/reference/generated/numpy.{name}.html"
XARRAY = "https://docs.xarray.dev/en/stable/generated/xarray.DataArray.where.html"
FOLDER = refs.data_dir

# ---------------------------------------------------------------- the data
air = load_csv("air_passengers.csv")
x = air["passengers"].to_numpy()                       # 144 months, 1949-1960, whole numbers
days = np.array([[calendar.monthrange(y, m)[1] for m in range(1, 13)] for y in range(1949, 1961)], float)
iris = load_csv("iris.csv")
MEASURES = ["Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"]
iris_block = iris[MEASURES].to_numpy().reshape(3, 50, 4)    # species x flower x measure (the rows are by species)
mtcars = load_csv("mtcars.csv")
pi = read_nist("PiDigits")
michelso = read_nist("Michelso")
longley = read_nist("Longley")
refs.data("nist_PiDigits", pi.data[["y"]])
refs.data("nist_Michelso", michelso.data[["y"]])
refs.data("nist_Longley", longley.data)
refs.data("nist_Longley_certified", pd.DataFrame({"term": [f"B{i}" for i in range(7)],
                                                   "certified": [longley.certified[f"B{i}"] for i in range(7)]}))
airquality = r_dataset("airquality") if HAS_R else None
if HAS_R:
    refs.data("airquality", airquality)

# NumPy's own files and netCDF files, written here so that the notebook reads files made by NumPy and xarray themselves
np.save(FOLDER / "nist_PiDigits.npy", pi.data["y"].to_numpy(dtype=np.float64))
np.save(FOLDER / "nist_Longley.npy", longley.data.to_numpy(dtype=np.float64))
np.savez_compressed(FOLDER / "iris.npz", iris=iris_block)
np.save(FOLDER / "air_passengers_int16.npy", x.astype(np.int16).reshape(12, 12))
NETCDF = {"ozone": ("Ozone", "int16"), "solar": ("Solar.R", "int32")}
if HAS_R:
    import xarray as xr

    for name, (column, kind) in NETCDF.items():
        values = airquality[column].to_numpy()
        stored = np.where(np.isnan(values), -999, values).astype(kind)   # the file marks an empty day with -999
        xr.Dataset({name: (("day",), stored)}).to_netcdf(FOLDER / f"airquality_{name}_{kind}.nc", engine="h5netcdf")


def rv(dataset, check, name, values, source, url, tolerance=SAME, how="relative"):
    refs.run_vector(dataset, check, name, values, source, url, "base" if source.startswith("R ") else "numpy", tolerance, how)


def kind_words(dtype):
    return {"b": "yes or no", "i": "whole numbers", "u": "whole numbers", "f": "decimal numbers"}[np.dtype(dtype).kind]


def limits(dtype):
    """The limits NumPy gives for a kind: np.iinfo for whole numbers (no eps, no precision), np.finfo for decimals."""
    dtype = np.dtype(dtype)
    if dtype.kind in "iu":
        info = np.iinfo(dtype)
        return {"smallest": int(info.min), "biggest": int(info.max), "step_at_one": np.nan, "digits_it_keeps": np.nan}
    info = np.finfo(dtype)
    return {"smallest": float(info.min), "biggest": float(info.max), "step_at_one": float(info.eps),
            "digits_it_keeps": int(info.precision)}


def run_limits(dataset, check, dtype, call):
    refs.run_all(dataset, check, limits(dtype), f"NumPy {call}", NUMPY.format(name="finfo" if np.dtype(dtype).kind == "f"
                                                                                else "iinfo"), "numpy", EXACT, "absolute")


# ---------------------------------------------------------------- 1. weighted averages: find_average(weights=)
refs.certified("NIST PiDigits", "nums.find_average (weights=, the counts of nums.count_each)", "weighted average",
               pi.certified["mean"], 10, "NIST StRD certified mean", NIST_UNIV.format(name="PiDigits"))
if HAS_R:
    r = r_run("list(w = weighted.mean(Ozone, Wind, na.rm = TRUE))", airquality[["Ozone", "Wind"]])
    refs.run("airquality (R datasets)", "nums.find_average (weights=, empty values left out)", "weighted average", r["w"],
             "R weighted.mean(na.rm = TRUE)", rman("stats", "weighted.mean"), "base", SAME)
    r = r_run("g <- matrix(x, 12, byrow = TRUE); d <- matrix(days, 12, byrow = TRUE)\n"
                 "list(a = sapply(1:12, function(i) weighted.mean(g[i, ], d[i, ])))", {"x": x, "days": days.ravel()})
    rv("AirPassengers, 12 years x 12 months", 'grid.find_average (weights=days in each month, in_each="row")',
       "average of each year", r["a"], "R weighted.mean of each row", rman("stats", "weighted.mean"))

# ---------------------------------------------------------------- 2. sliding without the flip: convolve_with(flip=False)
if HAS_R:
    r = r_run("y <- stats::filter(x, c(-1, 0, 1), sides = 1); list(c = as.numeric(y[3:length(x)]))", {"x": x})
    rv("AirPassengers", 'nums.convolve_with ([1, 0, -1], flip=False, keep="overlap")', "slid", r["c"],
       "R stats::filter (x[i] - x[i + 2], the same pattern turned round)", rman("stats", "filter"), 1e-9, "absolute")

# ---------------------------------------------------------------- 3. comparing number by number (one for each)
if HAS_R:
    r = r_run("n <- length(x); later <- x[13:n]; before <- x[1:(n - 12)]\n"
                 "list(close = as.numeric(abs(later - before) <= 10), above = as.numeric(later > before),\n"
                 "     bigger = pmax(later, before))", {"x": x})
    check = "AirPassengers, each month against the same month a year before"
    rv(check, "nums.turn_into_yes_or_no (is_equal_to=other numbers, within=10)", "yes", r["close"],
       "R abs(later - before) <= 10", rman("base", "Arithmetic"), EXACT, "absolute")
    rv(check, "nums.turn_into_yes_or_no (is_above=other numbers)", "yes", r["above"], "R later > before",
       rman("base", "Comparison"), EXACT, "absolute")
    rv(check, "nums.replace_each_number_that (is_below=other numbers, with_value=other numbers)", "number", r["bigger"],
       "R pmax", rman("base", "Extremes"), EXACT, "absolute")

# ---------------------------------------------------------------- 4. what kind of number each is: is_=
if HAS_R:
    r = r_run("list(all_ozone = as.numeric(all(is.finite(Ozone))), all_wind = as.numeric(all(is.finite(Wind))),\n"
                 "     any_inf = as.numeric(any(is.infinite(Ozone))), each = as.numeric(is.finite(Ozone)))",
                 airquality[["Ozone", "Wind"]])
    ds = "airquality (R datasets)"
    refs.run_all(ds, 'nums.check_if_all_numbers (is_="finite")', {"Ozone": r["all_ozone"], "Wind": r["all_wind"]},
                 "R all(is.finite())", rman("base", "is.finite"), "base", EXACT, "absolute")
    refs.run(ds, 'nums.check_if_any_number (is_="infinite")', "Ozone", r["any_inf"], "R any(is.infinite())",
             rman("base", "is.finite"), "base", EXACT, "absolute")
    rv(ds, 'nums.turn_into_yes_or_no (is_="finite")', "Ozone finite", r["each"], "R is.finite",
       rman("base", "is.finite"), EXACT, "absolute")

# ---------------------------------------------------------------- 5. a new shape filled with a number: change_shape_to(fill=0)
if HAS_R:
    r = r_run("m <- matrix(c(x, rep(0, 6)), nrow = 10, ncol = 15, byrow = TRUE); list(v = as.vector(t(m)))", {"x": x})
    rv("AirPassengers, 12 x 12 block", "block.change_shape_to (10, 15, fill=0)", "number, row by row", r["v"],
       "R matrix(c(x, rep(0, 6)), 10, 15, byrow = TRUE)", rman("base", "matrix"), EXACT, "absolute")

# ---------------------------------------------------------------- 6. counts in bins of three columns at once
EDGES = {"Sepal.Length": [4, 5, 6, 7, 8], "Petal.Length": [1, 2, 3, 4, 5, 6, 7], "Petal.Width": [0, 0.5, 1, 1.5, 2, 2.5]}
if HAS_R:
    r = r_run("""b <- function(v, e) factor(findInterval(v, e, rightmost.closed = TRUE), levels = seq_len(length(e) - 1))
                    t3 <- table(b(sl, c(4, 5, 6, 7, 8)), b(pl, c(1, 2, 3, 4, 5, 6, 7)), b(pw, c(0, 0.5, 1, 1.5, 2, 2.5)))
                    list(v = as.numeric(aperm(t3, c(3, 2, 1))))""",
                 {"sl": iris["Sepal.Length"], "pl": iris["Petal.Length"], "pw": iris["Petal.Width"]})
    rv("iris", "nums.count_in_bins (together_with=[second, third], other_edges=[...])", "count, first direction slowest",
       r["v"], "R table of findInterval(rightmost.closed = TRUE): left edge in, the last bin's right edge too",
       rman("base", "findInterval"), EXACT, "absolute")

# ---------------------------------------------------------------- 7. NumPy's own files, and netCDF kept on disk
refs.certified("NIST PiDigits, a NumPy .npy file", "sdata.number_list (a .npy file)", "average", pi.certified["mean"], 10,
               "NIST StRD certified mean", NIST_UNIV.format(name="PiDigits"))
refs.run("NIST PiDigits, a NumPy .npy file", "sdata.number_list (a .npy file)", "count", 5000, "NIST StRD PiDigits (5000 digits)",
         NIST_UNIV.format(name="PiDigits"), "numpy", EXACT, "absolute")
refs.certified("NIST PiDigits, saved by simplydata", 'nums.save ("x.npy"), read back', "average", pi.certified["mean"], 10,
               "NIST StRD certified mean", NIST_UNIV.format(name="PiDigits"))
if HAS_R:
    r = r_run("list(m = colMeans(cbind(y, x1, x2, x3, x4, x5, x6)))", longley.data)
    for dataset, check in (("NIST Longley, a NumPy .npy file", "sdata.number_grid (a .npy file)"),
                           ("NIST Longley, saved by simplydata", 'grid.save ("x.npy"), read back')):
        rv(dataset, check, "average of each column", r["m"], "R colMeans", rman("base", "colSums"))
    r = r_run("s <- rep(1:3, each = 50); list(m = as.vector(t(sapply(list(sl, sw, pl, pw), function(v) tapply(v, s, mean)))))",
                 {"sl": iris["Sepal.Length"], "sw": iris["Sepal.Width"], "pl": iris["Petal.Length"], "pw": iris["Petal.Width"]})
    species_by_measure = r["m"]     # t() of species x measure, read by column: species slowest, then measure
    for dataset, check in (("iris, a NumPy .npz file", 'sdata.number_block (a .npz file, values="iris")'),
                           ("iris, saved by simplydata", 'block.save ("x.npz"), read back')):
        rv(dataset, check, "average over the flowers, species slowest", species_by_measure, "R tapply(mean) by species",
           rman("base", "tapply"))
    r = r_run("list(t = rowSums(matrix(x, 12, byrow = TRUE)))", {"x": x})
    rv("AirPassengers, int16 .npy file kept on disk", 'block.find_total (over="month")', "total of each year", r["t"],
       "R rowSums", rman("base", "colSums"), EXACT, "absolute")
on_disk = np.load(FOLDER / "air_passengers_int16.npy", mmap_mode="r")
for stage in ("before reading", "after reading"):
    run_limits("AirPassengers, int16 .npy file kept on disk", f'find_kind_of_numbers (show="biggest and smallest"), {stage}',
               on_disk.dtype, "iinfo of np.load(mmap_mode=\"r\").dtype")
    refs.run("AirPassengers, int16 .npy file kept on disk", f"find_memory_used, {stage}", "bytes", on_disk.nbytes,
             "NumPy np.load(mmap_mode=\"r\").nbytes", NUMPY.format(name="ndarray.nbytes"), "numpy", EXACT, "absolute")
    refs.run_vector("AirPassengers, int16 .npy file kept on disk", f"find_kind_of_numbers, {stage}", "kind",
                    [kind_words(on_disk.dtype)], "NumPy dtype of np.load(mmap_mode=\"r\")", NUMPY.format(name="ndarray.dtype"),
                    "numpy", EXACT, "text")

if HAS_R:
    for name, (column, kind) in NETCDF.items():
        with xr.open_dataset(FOLDER / f"airquality_{name}_{kind}.nc", engine="h5netcdf") as found:
            marked = found[name].where(~found[name].isin([-999]))     # the kind xarray gives once the empties are marked
            dtype, nbytes = marked.dtype, int(marked.nbytes)
        ds = f"airquality {column}, netCDF {kind} with -999 for empty days"
        for stage in ("kept on disk, before reading", "kept on disk, after reading", "read at once"):
            run_limits(ds, f'find_kind_of_numbers (show="biggest and smallest"), {stage}', dtype,
                       f"finfo of xarray where(~isin([-999])).dtype ({dtype})")
            refs.run(ds, f"find_memory_used, {stage}", "bytes", nbytes, f"xarray where(~isin([-999])).nbytes ({dtype})", XARRAY,
                     "xarray", EXACT, "absolute")
        r = r_run(f"list(m = mean(`{column}`, na.rm = TRUE))", airquality[[column]])
        # float32 keeps about 7 digits: one step of float32 (finfo(float32).eps) for the int16 file, SAME for the float64 one
        tolerance = float(np.finfo(np.float32).eps) if np.dtype(dtype) == np.float32 else SAME
        for stage in ("kept on disk", "read at once"):
            refs.run(ds, f"block.find_average, {stage}", "average", r["m"], "R mean(na.rm = TRUE)", rman("base", "mean"), "base",
                     tolerance)

# ---------------------------------------------------------------- 8. multiplying blocks over named directions
if HAS_R:
    b = [longley.certified[f"B{i}"] for i in range(7)]
    r = r_run("X <- cbind(1, x1, x2, x3, x4, x5, x6); list(f = as.vector(X %*% b))", {**{c: longley.data[c] for c in
                                                                                         longley.data.columns}, "b": b})
    rv("NIST Longley, with the certified coefficients", 'block.find_dot_product_with (over="term")', "fitted value", r["f"],
       "R X %*% b (b: the NIST certified coefficients)", rman("base", "matmul"))
    W = [[1, 0, 0, 0], [0, 0, 1, 0], [0.5, 0.5, 0.5, 0.5]]
    r = r_run("""m <- cbind(sl, sw, pl, pw); W <- matrix(w, 3, byrow = TRUE); s <- rep(1:3, each = 50)
                    list(v = sapply(1:150, function(i) sum(m[i, ] * W[s[i], ])))""",
                 {"sl": iris["Sepal.Length"], "sw": iris["Sepal.Width"], "pl": iris["Petal.Length"], "pw": iris["Petal.Width"],
                  "w": np.ravel(W)})
    rv("iris, species x flower x measure", 'block.find_dot_product_with (over="measure"; species kept, place by place)',
       "weighted sum, species slowest", r["v"], "R sum(m[i, ] * W[species, ]) for each flower", rman("base", "sum"))

# ---------------------------------------------------------------- 9. a summary of your own: find_summary(by_running=)
refs.certified("NIST Michelso", "nums.find_summary (by_running=your own average)", "average", michelso.certified["mean"], 10,
               "NIST StRD certified mean", NIST_UNIV.format(name="Michelso"))
if HAS_R:
    r = r_run("list(s = diff(range(mpg)))", mtcars[["mpg"]])
    refs.run("mtcars", "nums.find_summary (by_running=biggest less smallest)", "spread", r["s"], "R diff(range())",
             rman("base", "range"), "base", SAME)
    r = r_run("g <- matrix(x, 12, byrow = TRUE); list(s = apply(g, 1, function(v) max(v) - min(v)))", {"x": x})
    rv("AirPassengers, 12 years x 12 months", 'grid.find_summary (by_running=biggest less smallest, in_each="row")',
       "spread of each year", r["s"], "R apply(g, 1, function(v) max(v) - min(v))", rman("base", "apply"))
    r = r_run("s <- rep(1:3, each = 50); f <- function(v) max(v) - min(v)\n"
                 "list(m = as.vector(t(sapply(list(sl, sw, pl, pw), function(v) tapply(v, s, f)))))",
                 {"sl": iris["Sepal.Length"], "sw": iris["Sepal.Width"], "pl": iris["Petal.Length"], "pw": iris["Petal.Width"]})
    rv("iris, species x flower x measure", 'block.find_summary (by_running=biggest less smallest, over="flower")',
       "spread, species slowest", r["m"], "R tapply(max - min) by species", rman("base", "tapply"))

# ---------------------------------------------------------------- 10. kinds of numbers, turning them into another kind, memory
cyl, mpg = mtcars["cyl"].to_numpy(), mtcars["mpg"].to_numpy()
for name, values in (("cyl", cyl), ("mpg", mpg), ("mpg above 20", mpg > 20)):
    refs.run_vector("mtcars", "nums.find_kind_of_numbers", f"{name}: kind", [kind_words(np.asarray(values).dtype)],
                    f"NumPy dtype of the column ({np.asarray(values).dtype})", NUMPY.format(name="ndarray.dtype"), "numpy", EXACT, "text")
for name, values in (("cyl", cyl), ("mpg", mpg)):
    run_limits("mtcars", f'nums.find_kind_of_numbers (show="biggest and smallest"), {name}', values.dtype,
               f"{'finfo' if values.dtype.kind == 'f' else 'iinfo'}({values.dtype})")
run_limits("AirPassengers, 12 years x 12 months", 'grid.find_kind_of_numbers (show="biggest and smallest")', x.dtype,
           f"iinfo({x.dtype})")
if HAS_R:
    r = r_run("n <- length(x); list(w = as.integer(round(x / 7)), above = sum(x[13:n] > x[1:(n - 12)]))", {"x": x})
    rv("AirPassengers", "nums.turn_into_whole_numbers (after divide_by(7).round_to())", "whole number", r["w"],
       "R as.integer(round(x / 7))", rman("base", "integer"), EXACT, "absolute")
    refs.run("AirPassengers", "nums.turn_into_whole_numbers (yes or no: above the same month a year before)", "total", r["above"],
             "R sum(later > before)", rman("base", "Comparison"), "base", EXACT, "absolute")
    r = r_run("list(h = cyl / 2)", mtcars[["cyl"]])
    rv("mtcars", "nums.turn_into_decimal_numbers (then divide_by(2))", "half the cylinders", r["h"], "R cyl / 2",
       rman("base", "Arithmetic"), EXACT, "absolute")
for check, values in (("nums.turn_into_whole_numbers", np.round(x / 7).astype(np.int64)),
                      ("nums.turn_into_decimal_numbers", cyl.astype(np.float64))):
    refs.run_vector("AirPassengers" if "whole" in check else "mtcars", f"{check}: kind afterwards", "kind", [kind_words(values.dtype)],
                    f"NumPy astype ({values.dtype})", NUMPY.format(name="ndarray.astype"), "numpy", EXACT, "text")
for dataset, check, nbytes in (("AirPassengers", "nums.find_memory_used", x.astype(np.int64).nbytes),
                               ("AirPassengers, as decimal numbers", "nums.find_memory_used", x.astype(np.float64).nbytes),
                               ("AirPassengers, 12 years x 12 months", "grid.find_memory_used", x.astype(np.int64).reshape(12, 12).nbytes),
                               ("iris, species x flower x measure", "block.find_memory_used", iris_block.nbytes)):
    refs.run(dataset, check, "bytes", nbytes, "NumPy nbytes", NUMPY.format(name="ndarray.nbytes"), "numpy", EXACT, "absolute")
refs.run("mtcars", "table.find_memory_used", "bytes", int(mtcars.memory_usage(deep=True).sum()),
         "pandas read_csv(...).memory_usage(deep=True).sum()",
         "https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.memory_usage.html", "pandas", EXACT, "absolute")

# ---------------------------------------------------------------- 11. whole numbers written in another base
if HAS_R:
    for base in (2, 7, 16, 36):
        r = r_run(f"""digits <- c(0:9, LETTERS)
                         to_base <- function(v) {{ s <- ""; repeat {{ s <- paste0(digits[v %% {base} + 1], s); v <- v %/% {base}
                                                                     if (v == 0) break }}; s }}
                         list(t = vapply(as.integer(hp), to_base, ""))""", mtcars[["hp"]])
        refs.run_vector("mtcars", f'nums.find_number_fact ("written in base", base={base})', "answer", r["t"],
                        "R: repeated %% and %/% (a base-R function of three lines)", rman("base", "Arithmetic"), "base", EXACT, "text")

refs.save()
