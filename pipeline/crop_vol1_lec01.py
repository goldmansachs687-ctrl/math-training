"""复用已导出的高清页，重建第 1 讲的原题与原书阅读配图。"""
from crop_handout import run as crop_handout
from crop_workbook import run as crop_workbook
from crop_reading import run as crop_reading

if __name__ == "__main__":
    crop_handout()
    crop_workbook()
    crop_reading()
