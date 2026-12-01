test_that("the KEGG hierarchy is parsed level by level", {
  expect_message(kegg <- funprofiler_kegg(mini_kegg()), "November 30, 2026")
  expect_equal(attr(kegg, "kegg_updated"), "November 30, 2026")
  expect_named(kegg, c("ko", "ko_symbol", "ko_name", "ec", "category",
                       "class", "pathway", "pathway_id", "type"))
  expect_equal(nrow(kegg), 7)

  glk <- kegg[kegg$ko == "K00845", ]
  expect_equal(glk$pathway, c("Glycolysis / Gluconeogenesis",
                              "Galactose metabolism"))
  expect_equal(glk$pathway_id, c("ko00010", "ko00052"))
  expect_equal(unique(glk$type), "pathway")
  expect_equal(unique(glk$class), "Carbohydrate metabolism")

  pgi <- kegg[kegg$ko == "K01810", ]
  expect_equal(pgi$ko_symbol, rep("GPI, pgi", 3))
  expect_equal(pgi$type, c("pathway", "pathway", "other"))
  expect_equal(pgi$class[3], "Global maps only")
  expect_equal(pgi$pathway_id[3], "01100")

  abc <- kegg[kegg$ko == "K01990", ]
  expect_equal(abc$type, "brite")
  expect_equal(abc$pathway, "Transporters")
  expect_equal(abc$pathway_id, "ko02000")
  expect_true(is.na(abc$ec))
  expect_equal(abc$ko_name, "ABC-2 type transport system ATP-binding protein")
  expect_equal(abc$category, "Brite Hierarchies")
})

test_that("per-KO annotation lists only pathway maps", {
  ann <- funprofiler2lab:::kegg_per_ko(mini_kegg())
  expect_equal(anyDuplicated(ann$ko), 0)
  expect_equal(ann$pathway[ann$ko == "K01810"],
               "Glycolysis / Gluconeogenesis; Starch and sucrose metabolism")
  expect_true(is.na(ann$pathway[ann$ko == "K07497"]))
  # ko: prefixes are accepted
  kegg <- data.frame(ko = "ko:K1", ko_symbol = "a", ko_name = "b")
  expect_equal(funprofiler2lab:::kegg_per_ko(kegg)$ko, "K1")
})

test_that("a file that is not a hierarchy is an error", {
  f <- tempfile(fileext = ".keg")
  writeLines(c("hello", "world"), f)
  expect_error(funprofiler_kegg(f), "not a KEGG BRITE hierarchy")
})

test_that("a failed download is an error and leaves no file", {
  f <- file.path(new_tempdir(), "kegg", "ko.keg")
  expect_error(
    suppressMessages(funprofiler_kegg(f, url = "file:///no/such/file")),
    "Could not download"
  )
  expect_false(file.exists(f))
})
