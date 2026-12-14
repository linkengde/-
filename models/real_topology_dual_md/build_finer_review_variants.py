"""生成超细组几何备选，并用同一视角渲染入选的原子模型。"""
import argparse
import json

import numpy as np
from scipy.ndimage import distance_transform_edt

from build_xrt_candidates import GRID, OUT, SIZE, atomize, grow, measure



def face_scores(mask):
    """测量四个侧面连续陶瓷斑块的局部半径，越小表示宽斑块越少。"""
    result = []
    for axis in (0, 1):
        for edge in (0, -1):
            face = np.take(mask, edge, axis=axis)
            distance = distance_transform_edt(np.pad(face, 1), sampling=SIZE[axis] / GRID[axis])[1:-1, 1:-1]
            result.append(float(np.percentile(distance[face], 90)))
    return result


def render(folder, destination, add_to_scene, view, renderer, size):
    """直接渲染 LAMMPS 坐标，按相区分原子颜色。"""
    from ovito.io import import_file
    from ovito.modifiers import PythonModifier

    def style(frame, data):
        silver = np.asarray(data.particles.particle_types) == 4
        colors = np.where(silver[:, None], [.52, .74, .84], [.14, .24, .30])
        data.particles_.create_property("Color", data=colors)
        data.particles_.create_property("Radius", data=np.where(silver, 1.12, .91))
        data.cell_.vis.enabled = False

    pipeline = import_file(str(folder / "atoms.data"), atom_style="atomic")
    pipeline.modifiers.append(PythonModifier(function=style))
    if add_to_scene:
        pipeline.add_to_scene()
    try:
        # 每版材料区相同，沿用首个结构的相机参数。
        if view.fov == 0:
            view.zoom_all(size=size)
        view.render_image(filename=str(destination), size=size, background=(1, 1, 1), renderer=renderer)
    finally:
        pipeline.remove_from_scene()


def main():
    from PIL import Image, ImageDraw, ImageFont
    from ovito.vis import OSPRayRenderer, Viewport

    parser = argparse.ArgumentParser()
    parser.add_argument("--group", choices=("ultrafine", "micro"), default="ultrafine")
    micro = parser.parse_args().group == "micro"
    # 微米组独立生长；左上放用户选定的超细 B，便于直接比较。
    review = OUT / ("micro_review" if micro else "finer_review")
    review.mkdir(exist_ok=True)
    reference = OUT / ("finer_review/B" if micro else "ultrafine_finer")
    archive = json.loads((reference / "geometry_report.json").read_text())
    source = reference / "phase_field.npz" if micro else OUT / (archive["candidate"]["name"] + ".npz")
    with np.load(source) as data:
        reference_scores = face_scores(data["skeleton"])
    target = .588 if micro else .53
    probabilities = (.0007, .0015, .0025) if micro else (.008, .012, .016)
    catalogue = []
    candidates = []
    # 用不同成核密度和随机种子获得几种疏密，再按侧面宽斑块筛选。
    for probability in probabilities:
        group = []
        for seed in (20261203, 20261204, 20261205):
            growth_target = target
            for _ in range(5):
                mask = grow(growth_target, probability, seed)
                error = float(mask.mean()) - target
                if abs(error) <= .001:
                    break
                growth_target -= error
            phase, area = measure(mask)
            sides = face_scores(mask)
            passes = abs(error) <= .005 and all(
                all(p["spans_xyz"]) and p["largest_fraction"] >= .999 for p in phase.values()
            )
            record = dict(core_probability=probability, seed=seed,
                          ceramic_fraction=float(mask.mean()), passes=passes,
                          side_patch_radius_p90_A=sides, worst_side_score_A=max(sides),
                          interface_area_density_A_inv=area, phases=phase)
            catalogue.append(record)
            if passes:
                group.append((record, mask))
        candidates.append(sorted(group, key=lambda pair: (pair[0]["worst_side_score_A"],
                                                            np.mean(pair[0]["side_patch_radius_p90_A"]))))
    selected = []
    for options in candidates:
        label = ("M" + str(len(selected) + 1)) if micro else chr(ord("A") + len(selected))
        folder = review / label
        folder.mkdir(exist_ok=True)
        for record, mask in options:
            try:
                report = atomize(mask, folder)
            except RuntimeError as exc:
                record["atomic_rejection"] = str(exc)
                continue
            np.savez_compressed(folder / "phase_field.npz", skeleton=mask, size_A=SIZE)
            record["variant"] = label
            (folder / "geometry_report.json").write_text(
                json.dumps({"candidate": record, "atomic_model": report}, indent=2) + "\n")
            selected.append((label, folder))
            print(label, record["core_probability"], record["seed"], flush=True)
            break

    (review / "catalogue.json").write_text(json.dumps({
        "reference_side_patch_radius_p90_A": reference_scores, "attempts": catalogue,
    }, indent=2) + "\n")
    if len(selected) != len(probabilities):
        raise RuntimeError("部分成核密度未获得合格原子模型")

    size = (900, 760)
    items = [(("超细 B（已选）" if micro else "现有细化版"), reference)] + selected
    columns = 2
    width = columns * size[0]
    height = 90 + ((len(items)+1)//2)*(size[1]+44)
    canvas = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(canvas)
    font_path = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
    title = ImageFont.truetype(font_path, 34, index=2)
    label_font = ImageFont.truetype(font_path, 28, index=2)
    draw.text((width//2, 8), ("微米骨架三维备选" if micro else "超细骨架三维备选"), anchor="mt", fill="#18232b", font=title)
    draw.text((width//2, 52), "浅蓝 Ag    深蓝灰 Ti3SiC2    材料区 20 × 20 × 20 nm",
              anchor="mt", fill="#18232b", font=label_font)
    renderer = OSPRayRenderer(samples_per_pixel=4, refinement_iterations=1)
    view = Viewport(type=Viewport.Type.Ortho, camera_dir=(-.30, -1, -.84))
    # 固定取景，相同尺寸的立方体在不同面板直接对比。
    view.camera_pos = (100, 100, 100)
    view.fov = 184
    for index, (label, folder) in enumerate(items):
        destination = review / "reference.png" if index == 0 else folder / "ovito_whole_model.png"
        render(folder, destination, True, view, renderer, size)
        x = index % columns * size[0]
        y = 90 + index // columns * (size[1]+44)
        draw.text((x+size[0]//2, y), label, anchor="mt", fill="#18232b", font=label_font)
        with Image.open(destination) as image:
            canvas.paste(image.convert("RGB"), (x, y+44))
    canvas.save(review / "ovito_selection.png")


if __name__ == "__main__":
    main()
