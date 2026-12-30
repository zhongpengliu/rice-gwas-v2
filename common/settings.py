"""严格读取元数据和参数，未知键、重名、非法类型或矛盾阈值立即停止。"""
import re

import yaml



class StrictLoader(yaml.SafeLoader):
    def construct_scalar(self, node):
        # 在 YAML 自动转换之前拒绝八进制、十六进制和六十进制等歧义写法，含列表元素。
        kind = node.tag.rsplit(":", 1)[-1]
        raw = node.value
        if kind == "int" and not re.fullmatch(r"[+-]?(0|[1-9][0-9]*)", raw):
            raise ValueError(f"第 {node.start_mark.line + 1} 行请使用十进制整数，收到 {raw!r}")
        if kind == "float" and (":" in raw or "_" in raw):
            raise ValueError(f"第 {node.start_mark.line + 1} 行浮点数写法有歧义 {raw!r}")
        return super().construct_scalar(node)

    def construct_mapping(self, node, deep=False):
        result = {}
        for key, value in node.value:
            name = self.construct_object(key, deep=True)
            if type(name) is not str or name in result:
                raise ValueError(f"第 {key.start_mark.line + 1} 行的键重复或不是文本 {name!r}")
            if value.tag.endswith(":bool") and value.value not in ("true", "false"):
                raise ValueError(f"{name} 的布尔值只接受 true 或 false")
            try:
                result[name] = self.construct_object(value, deep=True)
            except ValueError as exc:
                raise ValueError(f"{name} {exc}") from exc
        return result


def load_yaml(path):
    try:
        with path.open(encoding="utf-8") as stream:
            data = yaml.load(stream, Loader=StrictLoader)
    except (ValueError, yaml.YAMLError) as exc:
        raise ValueError(f"{path} 配置错误 {exc}") from exc
    if type(data) is not dict:
        raise ValueError(f"{path} 顶层必须是字段表")
    return data


def check_fields(data, spec, where):
    if type(data) is not dict:
        raise ValueError(f"{where} 必须是字段表")
    missing, extra = spec.keys() - data.keys(), data.keys() - spec.keys()
    if missing or extra:
        raise ValueError(f"{where} 缺少 {sorted(missing)}，多出 {sorted(extra)}")
    for key, rule in spec.items():
        value, label = data[key], f"{where}.{key}"
        if type(rule) is dict:
            check_fields(value, rule, label)
        elif not rule(value):
            raise ValueError(f"{label} 的值不合要求 {value!r}")


def text(x):
    return type(x) is str and x == x.strip() and x.isprintable() and bool(x)


def identifier(x):
    return text(x) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", x) is not None


def integer(x):
    return type(x) is int and x >= 0


def positive(x):
    return integer(x) and x > 0


def embedded(path):
    """沿用交接报告内已登记的实际 YAML，不能用当前目录的默认值替代历史参数。"""
    parts = path.read_text(encoding="utf8").split("\n~~~yaml\n")
    if len(parts)!=2 or "\n~~~" not in parts[1]:
        raise ValueError(f"没有唯一的实际参数块 {path}")
    try:
        result = yaml.load(parts[1].split("\n~~~",1)[0], Loader=StrictLoader)
    except yaml.YAMLError as exc:
        raise ValueError(f"实际参数格式无效 {path}") from exc
    if type(result) is not dict:
        raise ValueError(f"参数格式无效 {path}")
    return result
