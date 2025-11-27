#!/usr/bin/env python3
"""Phylo-Pruner: A small utility for pruning phylogenetic trees and generating iTOL annotations.

This script supports pruning leaves based on taxonomic identifiers or names with
NCBI taxonomy lookups and a best-effort fallback to raw name matching.
"""

import argparse
import logging
import sys
from typing import List, Optional

from ete3 import NCBITaxa, Tree

# --- Configuration & constants ---
VALID_RANKS = ["phylum", "class", "order", "family", "genus", "species"]
ITOL_HEADER = """DATASET_COLORSTRIP
SEPARATOR COMMA
DATASET_LABEL,{label}
COLOR,#ff0000
STRIP_WIDTH,25
MARGIN,0
SHOW_INTERNAL,0
STRIP_LABEL_POSITION,center
SHOW_LABELS,1
DATA"""
COLORS = [
    "#e6194b",
    "#3cb44b",
    "#ffe119",
    "#4363d8",
    "#f58231",
    "#911eb4",
    "#46f0f0",
    "#f032e6",
    "#bcf60c",
    "#fabebe",
]


# --- Logging setup ---
def setup_logging(verbosity: int, log_file: Optional[str] = None) -> logging.Logger:
    level = logging.INFO if verbosity == 1 else logging.DEBUG
    logger = logging.getLogger()
    logger.setLevel(level)

    formatter = logging.Formatter(
        "%(asctime)s - %(levelname)s - %(message)s", datefmt="%H:%M:%S"
    )

    ch = logging.StreamHandler(sys.stderr)
    ch.setFormatter(formatter)
    logger.addHandler(ch)

    if log_file:
        fh = logging.FileHandler(log_file)
        fh.setFormatter(formatter)
        logger.addHandler(fh)

    return logger


# --- Core logic classes ---
class TaxonomyManager:
    def __init__(self, db_path: Optional[str] = None, auto_update: bool = False):
        self.db_path = db_path
        self._ncbi: Optional[NCBITaxa] = None
        self.auto_update = auto_update

    @property
    def ncbi(self) -> NCBITaxa:
        if self._ncbi is None:
            self._ncbi = NCBITaxa(dbfile=self.db_path)
            if self.auto_update:
                logging.info("正在更新 NCBI 数据库...")
                self._ncbi.update_taxonomy_database()
        return self._ncbi

    def resolve_taxids(self, identifiers: List[str]) -> List[int]:
        valid_taxids: List[int] = []
        names: List[str] = []

        for ident in identifiers:
            ident = str(ident).strip()
            if not ident:
                continue
            if ident.isdigit():
                valid_taxids.append(int(ident))
            else:
                names.append(ident)

        if names:
            try:
                name_map = self.ncbi.get_name_translator(names)
            except Exception:  # pragma: no cover - handled by logging only
                name_map = {}

            for tax_list in name_map.values():
                valid_taxids.extend(tax_list)

            missed = len(names) - len(name_map)
            if missed > 0:
                logging.warning("注意：有 %d 个名称无法在数据库中找到。", missed)

        return list(set(valid_taxids))

    def get_rank_name(self, taxid: int, rank: str) -> Optional[str]:
        """Return the scientific name for a taxid at the requested rank."""

        try:
            lineage = self.ncbi.get_lineage(taxid)
            rank_map = self.ncbi.get_rank(lineage)
            name_map = self.ncbi.get_taxid_translator(lineage)
        except Exception:  # pragma: no cover - fall back to None
            return None

        for ancestor in lineage:
            if rank_map.get(ancestor) == rank:
                return name_map.get(ancestor)
        return None


# --- Enhanced pruning workflow ---
def prune_workflow(args: argparse.Namespace) -> None:
    mgr = TaxonomyManager(db_path=args.db_path)

    # --- Load targets from CLI and/or file ---
    targets: List[str] = []
    if args.taxids:
        targets.extend(args.taxids)
    if args.file:
        with open(args.file) as handle:
            targets.extend([line.strip() for line in handle if line.strip()])

    if not targets:
        logging.error("未提供任何目标 ID 或名称。")
        sys.exit(1)

    # --- Resolve to TaxIDs (may be empty, fallback still works) ---
    target_taxids = mgr.resolve_taxids(targets)
    logging.info(
        "成功解析 TaxID 数量：%d（部分名称可能无法解析，将 fallback 字符串匹配）",
        len(target_taxids),
    )

    # --- Load tree ---
    logging.info("加载进化树: %s", args.input)
    try:
        tree = Tree(args.input, format=1)
    except Exception as exc:  # pragma: no cover - runtime guard
        logging.error("加载树文件失败: %s", exc)
        sys.exit(1)

    # --- Match leaves ---
    leaves_to_keep = []
    leaf_count = 0

    logging.info("正在分析树节点...")
    for leaf in tree.get_leaves():
        leaf_count += 1
        name = leaf.name.strip()
        tid: Optional[int] = None

        # Case 1: name is a pure number (TaxID)
        if name.isdigit():
            tid = int(name)

        # Case 2: try NCBI name resolution
        else:
            resolved = mgr.resolve_taxids([name])
            if resolved:
                tid = resolved[0]

        # Case 3: automatic fallback: direct name match
        if name in targets:
            leaves_to_keep.append(leaf)
            continue

        # Case 4: TaxID matched
        if tid and tid in target_taxids:
            leaves_to_keep.append(leaf)
            leaf.add_features(taxid=tid)

    # --- Error handling ---
    if not leaves_to_keep:
        logging.error("错误：树中没有任何节点匹配你的目标列表（即使 fallback）。")
        sys.exit(1)

    logging.info("树中共有 %d 个叶节点，将保留 %d 个。", leaf_count, len(leaves_to_keep))

    # --- Prune tree ---
    tree.prune(leaves_to_keep, preserve_branch_length=True)
    tree.write(outfile=args.output, format=1)
    logging.info("剪枝完成！文件已保存至：%s", args.output)

    # --- Generate iTOL annotation (optional) ---
    if args.itol:
        logging.info("正在生成 iTOL 注释文件...")
        with open(args.itol, "w") as handle:
            handle.write(ITOL_HEADER.format(label=args.rank))
            handle.write("\n")

            color_map = {}
            color_idx = 0

            for leaf in tree.get_leaves():
                name = leaf.name
                group = "Unclassified"

                if hasattr(leaf, "taxid"):
                    group = mgr.get_rank_name(leaf.taxid, args.rank) or "Unclassified"

                if group not in color_map:
                    color_map[group] = COLORS[color_idx % len(COLORS)]
                    color_idx += 1

                color = color_map[group]
                handle.write(f"{name},{color},{group}\n")

        logging.info("iTOL 注释已保存：%s", args.itol)


# --- CLI entrypoint ---
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Phylo-Pruner: 进化树修剪与注释工具（增强版）"
    )
    subparsers = parser.add_subparsers(dest="command")

    p_db = subparsers.add_parser("update-db")
    p_db.add_argument("--db-path", required=True)

    p_prune = subparsers.add_parser("prune")
    p_prune.add_argument("-i", "--input", required=True)
    p_prune.add_argument("-o", "--output", required=True)
    p_prune.add_argument("--db-path", required=True)
    p_prune.add_argument("--taxids", nargs="+")
    p_prune.add_argument("--file")
    p_prune.add_argument("--itol")
    p_prune.add_argument("--rank", default="phylum", choices=VALID_RANKS)

    args = parser.parse_args()
    setup_logging(1)

    if args.command == "update-db":
        TaxonomyManager(db_path=args.db_path, auto_update=True).ncbi
    elif args.command == "prune":
        prune_workflow(args)
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
