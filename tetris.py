import sys
import random
import pygame
from dataclasses import dataclass
from typing import List, Tuple, Optional

# Game configuration
WINDOW_WIDTH = 420
WINDOW_HEIGHT = 640
PLAYFIELD_COLS = 10
PLAYFIELD_ROWS = 20
BLOCK_SIZE = 28
SIDE_PANEL_WIDTH = WINDOW_WIDTH - PLAYFIELD_COLS * BLOCK_SIZE
FPS = 60

# Colors
BLACK = (18, 18, 18)
WHITE = (240, 240, 240)
GRAY = (60, 60, 60)
LIGHT_GRAY = (100, 100, 100)

COLORS = {
    'I': (0, 240, 240),
    'O': (240, 240, 0),
    'T': (160, 0, 240),
    'S': (0, 240, 0),
    'Z': (240, 0, 0),
    'J': (0, 0, 240),
    'L': (240, 160, 0),
}

# Tetromino shapes (rotation states as 4x4 matrices)
SHAPES = {
    'I': [
        [[0,0,0,0],
         [1,1,1,1],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,0,1,0],
         [0,0,1,0],
         [0,0,1,0],
         [0,0,1,0]],
        [[0,0,0,0],
         [0,0,0,0],
         [1,1,1,1],
         [0,0,0,0]],
        [[0,1,0,0],
         [0,1,0,0],
         [0,1,0,0],
         [0,1,0,0]],
    ],
    'O': [
        [[0,1,1,0],
         [0,1,1,0],
         [0,0,0,0],
         [0,0,0,0]]
    ] * 4,
    'T': [
        [[0,1,0,0],
         [1,1,1,0],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [0,1,1,0],
         [0,1,0,0],
         [0,0,0,0]],
        [[0,0,0,0],
         [1,1,1,0],
         [0,1,0,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [1,1,0,0],
         [0,1,0,0],
         [0,0,0,0]],
    ],
    'S': [
        [[0,1,1,0],
         [1,1,0,0],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [0,1,1,0],
         [0,0,1,0],
         [0,0,0,0]],
        [[0,0,0,0],
         [0,1,1,0],
         [1,1,0,0],
         [0,0,0,0]],
        [[1,0,0,0],
         [1,1,0,0],
         [0,1,0,0],
         [0,0,0,0]],
    ],
    'Z': [
        [[1,1,0,0],
         [0,1,1,0],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,0,1,0],
         [0,1,1,0],
         [0,1,0,0],
         [0,0,0,0]],
        [[0,0,0,0],
         [1,1,0,0],
         [0,1,1,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [1,1,0,0],
         [1,0,0,0],
         [0,0,0,0]],
    ],
    'J': [
        [[1,0,0,0],
         [1,1,1,0],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,1,1,0],
         [0,1,0,0],
         [0,1,0,0],
         [0,0,0,0]],
        [[0,0,0,0],
         [1,1,1,0],
         [0,0,1,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [0,1,0,0],
         [1,1,0,0],
         [0,0,0,0]],
    ],
    'L': [
        [[0,0,1,0],
         [1,1,1,0],
         [0,0,0,0],
         [0,0,0,0]],
        [[0,1,0,0],
         [0,1,0,0],
         [0,1,1,0],
         [0,0,0,0]],
        [[0,0,0,0],
         [1,1,1,0],
         [1,0,0,0],
         [0,0,0,0]],
        [[1,1,0,0],
         [0,1,0,0],
         [0,1,0,0],
         [0,0,0,0]],
    ],
}

@dataclass
class Piece:
    kind: str
    rotation: int
    x: int
    y: int

    @property
    def matrix(self) -> List[List[int]]:
        return SHAPES[self.kind][self.rotation]

    def rotated(self, delta: int) -> 'Piece':
        total = len(SHAPES[self.kind])
        return Piece(self.kind, (self.rotation + delta) % total, self.x, self.y)


def create_grid() -> List[List[Optional[str]]]:
    return [[None for _ in range(PLAYFIELD_COLS)] for _ in range(PLAYFIELD_ROWS)]


def can_move(grid: List[List[Optional[str]]], piece: Piece, dx: int, dy: int) -> bool:
    for r in range(4):
        for c in range(4):
            if piece.matrix[r][c]:
                nx = piece.x + c + dx
                ny = piece.y + r + dy
                if nx < 0 or nx >= PLAYFIELD_COLS or ny >= PLAYFIELD_ROWS:
                    return False
                if ny >= 0 and grid[ny][nx] is not None:
                    return False
    return True


def fits(grid: List[List[Optional[str]]], piece: Piece) -> bool:
    for r in range(4):
        for c in range(4):
            if piece.matrix[r][c]:
                nx = piece.x + c
                ny = piece.y + r
                if nx < 0 or nx >= PLAYFIELD_COLS or ny >= PLAYFIELD_ROWS:
                    return False
                if ny >= 0 and grid[ny][nx] is not None:
                    return False
    return True


def lock_piece(grid: List[List[Optional[str]]], piece: Piece) -> None:
    for r in range(4):
        for c in range(4):
            if piece.matrix[r][c]:
                nx = piece.x + c
                ny = piece.y + r
                if 0 <= ny < PLAYFIELD_ROWS and 0 <= nx < PLAYFIELD_COLS:
                    grid[ny][nx] = piece.kind


def clear_lines(grid: List[List[Optional[str]]]) -> int:
    new_rows = [row for row in grid if any(cell is None for cell in row)]
    cleared = PLAYFIELD_ROWS - len(new_rows)
    for _ in range(cleared):
        new_rows.insert(0, [None] * PLAYFIELD_COLS)
    if cleared > 0:
        grid[:] = new_rows
    return cleared


def spawn_piece(kind: Optional[str] = None) -> Piece:
    if kind is None:
        kind = random.choice(list(SHAPES.keys()))
    # spawn near top, x center for 4-wide shapes
    spawn_x = (PLAYFIELD_COLS - 4) // 2
    spawn_y = -2
    return Piece(kind, 0, spawn_x, spawn_y)


def draw_block(surface, x, y, color):
    rect = pygame.Rect(x, y, BLOCK_SIZE, BLOCK_SIZE)
    pygame.draw.rect(surface, color, rect)
    pygame.draw.rect(surface, GRAY, rect, 2)


def draw_grid(surface, grid: List[List[Optional[str]]], origin: Tuple[int, int]):
    ox, oy = origin
    for r in range(PLAYFIELD_ROWS):
        for c in range(PLAYFIELD_COLS):
            cell = grid[r][c]
            x = ox + c * BLOCK_SIZE
            y = oy + r * BLOCK_SIZE
            color = LIGHT_GRAY if cell is None else COLORS[cell]
            draw_block(surface, x, y, color)


def draw_piece(surface, piece: Piece, origin: Tuple[int, int]):
    ox, oy = origin
    color = COLORS[piece.kind]
    for r in range(4):
        for c in range(4):
            if piece.matrix[r][c]:
                x = ox + (piece.x + c) * BLOCK_SIZE
                y = oy + (piece.y + r) * BLOCK_SIZE
                if y >= oy:  # only draw if inside visible area
                    draw_block(surface, x, y, color)


def ghost_piece_y(grid, piece: Piece) -> int:
    test = Piece(piece.kind, piece.rotation, piece.x, piece.y)
    while can_move(grid, test, 0, 1):
        test.y += 1
    return test.y


def draw_ghost(surface, grid, piece: Piece, origin: Tuple[int, int]):
    ox, oy = origin
    gy = ghost_piece_y(grid, piece)
    color = tuple(int(c * 0.3) for c in COLORS[piece.kind])
    for r in range(4):
        for c in range(4):
            if piece.matrix[r][c]:
                x = ox + (piece.x + c) * BLOCK_SIZE
                y = oy + (gy + r) * BLOCK_SIZE
                if y >= oy:
                    draw_block(surface, x, y, color)


def rotate_with_kicks(grid, piece: Piece, delta: int) -> Piece:
    rotated_piece = piece.rotated(delta)
    # Simple wall kicks: try small displacements
    kicks = [(0,0), (-1,0), (1,0), (0,-1), (-2,0), (2,0)]
    for dx, dy in kicks:
        candidate = Piece(rotated_piece.kind, rotated_piece.rotation, piece.x + dx, piece.y + dy)
        if fits(grid, candidate):
            return candidate
    return piece


def calc_speed(level: int) -> float:
    # seconds per cell drop
    # Approximate classic Tetris gravity curve
    level = max(0, min(level, 29))
    table = [
        0.80, 0.72, 0.63, 0.55, 0.47, 0.38, 0.30, 0.22, 0.14, 0.10,
        0.08, 0.07, 0.06, 0.05, 0.045, 0.040, 0.036, 0.033, 0.031, 0.030,
        0.029, 0.028, 0.027, 0.026, 0.025, 0.024, 0.023, 0.022, 0.021, 0.020
    ]
    return table[level]


def score_for_lines(lines: int, level: int) -> int:
    if lines == 1:
        return 40 * (level + 1)
    if lines == 2:
        return 100 * (level + 1)
    if lines == 3:
        return 300 * (level + 1)
    if lines >= 4:
        return 1200 * (level + 1)
    return 0


def main():
    pygame.init()
    pygame.display.set_caption('Python Tetris')

    surface = pygame.display.set_mode((WINDOW_WIDTH, WINDOW_HEIGHT))
    clock = pygame.time.Clock()

    play_origin = (SIDE_PANEL_WIDTH // 2, 20)
    grid = create_grid()

    bag: List[str] = []
    def next_from_bag() -> str:
        nonlocal bag
        if not bag:
            bag = list(SHAPES.keys())
            random.shuffle(bag)
        return bag.pop()

    current = spawn_piece(next_from_bag())
    hold: Optional[str] = None
    can_hold = True
    nxt = spawn_piece(next_from_bag())

    score = 0
    level = 0
    lines_cleared_total = 0

    drop_timer = 0.0
    soft_drop = False
    paused = False
    game_over = False

    font = pygame.font.SysFont('consolas', 20)
    big_font = pygame.font.SysFont('consolas', 32, bold=True)

    def reset_game():
        nonlocal grid, current, nxt, hold, can_hold, score, level, lines_cleared_total, drop_timer, soft_drop, paused, game_over, bag
        grid = create_grid()
        bag = []
        current = spawn_piece(next_from_bag())
        nxt = spawn_piece(next_from_bag())
        hold = None
        can_hold = True
        score = 0
        level = 0
        lines_cleared_total = 0
        drop_timer = 0.0
        soft_drop = False
        paused = False
        game_over = False

    running = True
    while running:
        dt = clock.tick(FPS) / 1000.0
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                running = False
            elif event.type == pygame.KEYDOWN:
                if event.key in (pygame.K_ESCAPE, pygame.K_q):
                    running = False
                if event.key == pygame.K_p:
                    if not game_over:
                        paused = not paused
                if event.key == pygame.K_r:
                    reset_game()
                if paused or game_over:
                    continue
                if event.key == pygame.K_LEFT:
                    if can_move(grid, current, -1, 0):
                        current.x -= 1
                elif event.key == pygame.K_RIGHT:
                    if can_move(grid, current, 1, 0):
                        current.x += 1
                elif event.key == pygame.K_DOWN:
                    soft_drop = True
                elif event.key == pygame.K_UP or event.key == pygame.K_x:
                    current = rotate_with_kicks(grid, current, 1)
                elif event.key == pygame.K_z:
                    current = rotate_with_kicks(grid, current, -1)
                elif event.key == pygame.K_SPACE:
                    # hard drop
                    while can_move(grid, current, 0, 1):
                        current.y += 1
                    lock_piece(grid, current)
                    lines = clear_lines(grid)
                    score += score_for_lines(lines, level) + 2 * (ghost_piece_y(grid, current) - current.y)
                    lines_cleared_total += lines
                    level = lines_cleared_total // 10
                    current = nxt
                    nxt = spawn_piece(next_from_bag())
                    can_hold = True
                    if not fits(grid, current):
                        game_over = True
                elif event.key == pygame.K_c:
                    if can_hold:
                        if hold is None:
                            hold = current.kind
                            current = nxt
                            nxt = spawn_piece(next_from_bag())
                        else:
                            hold, current = current.kind, spawn_piece(hold)
                        can_hold = False
                
            elif event.type == pygame.KEYUP:
                if event.key == pygame.K_DOWN:
                    soft_drop = False

        if not paused and not game_over:
            gravity = calc_speed(level)
            if soft_drop:
                gravity = min(gravity, 0.02)
            drop_timer += dt
            while drop_timer >= gravity:
                drop_timer -= gravity
                if can_move(grid, current, 0, 1):
                    current.y += 1
                else:
                    lock_piece(grid, current)
                    lines = clear_lines(grid)
                    score += score_for_lines(lines, level)
                    lines_cleared_total += lines
                    level = lines_cleared_total // 10
                    current = nxt
                    nxt = spawn_piece(next_from_bag())
                    can_hold = True
                    if not fits(grid, current):
                        game_over = True

        # Draw
        surface.fill(BLACK)
        # playfield border
        pf_rect = pygame.Rect(play_origin[0]-2, play_origin[1]-2, PLAYFIELD_COLS*BLOCK_SIZE+4, PLAYFIELD_ROWS*BLOCK_SIZE+4)
        pygame.draw.rect(surface, GRAY, pf_rect, 2)
        draw_grid(surface, grid, play_origin)
        if not game_over:
            draw_ghost(surface, grid, current, play_origin)
            draw_piece(surface, current, play_origin)

        # Side panel
        panel_x = PLAYFIELD_COLS * BLOCK_SIZE + (SIDE_PANEL_WIDTH // 4)
        def draw_text(text, y, font_obj=font, color=WHITE):
            img = font_obj.render(text, True, color)
            surface.blit(img, (panel_x, y))

        draw_text(f'Score: {score}', 30)
        draw_text(f'Level: {level}', 60)
        draw_text(f'Lines: {lines_cleared_total}', 90)

        # Next
        draw_text('Next:', 140)
        # draw next in a small box
        nx_origin = (panel_x, 170)
        preview = nxt
        for r in range(4):
            for c in range(4):
                if preview.matrix[r][c]:
                    draw_block(surface, nx_origin[0] + c*BLOCK_SIZE, nx_origin[1] + r*BLOCK_SIZE, COLORS[preview.kind])
        # Hold
        draw_text('Hold (C):', 320)
        if hold is not None:
            hold_piece_obj = spawn_piece(hold)
            hold_piece_obj.x = 0
            hold_piece_obj.y = 0
            for r in range(4):
                for c in range(4):
                    if hold_piece_obj.matrix[r][c]:
                        draw_block(surface, panel_x + c*BLOCK_SIZE, 350 + r*BLOCK_SIZE, COLORS[hold_piece_obj.kind])

        if paused:
            draw_text('PAUSED', 560, big_font)
        if game_over:
            draw_text('GAME OVER', 520, big_font)
            draw_text('Press R to restart', 560)

        pygame.display.flip()

    pygame.quit()
    sys.exit(0)


if __name__ == '__main__':
    main()
