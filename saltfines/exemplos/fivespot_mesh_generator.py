import gmsh
import math

def generate_fivespot_mesh(L=1.0, rw=0.1, lc_well=0.01, lc_domain=0.05, output_msh="fivespot_param.msh"):
    """
    Gera malha 2D de um quarto de five-spot e salva em formato .msh.
    
    Parâmetros:
    L         : Tamanho da aresta do domínio quadrado
    rw        : Raio dos poços injetor e produtor
    lc_well   : Tamanho característico dos elementos (refinamento) próximo aos poços
    lc_domain : Tamanho característico da malha no restante do domínio
    """
    gmsh.initialize()
    
    if not output_msh.endswith(".msh"):
        output_msh += ".msh"
        
    gmsh.model.add("fivespot_param")

    # 1. Construção da Geometria via OpenCASCADE (OCC)
    # Retângulo principal representando 1/4 do padrão five-spot
    gmsh.model.occ.addRectangle(0, 0, 0, L, L, 1)
    
    # Discos para os poços (injetor na origem, produtor em L,L)
    gmsh.model.occ.addDisk(0, 0, 0, rw, rw, 2)
    gmsh.model.occ.addDisk(L, L, 0, rw, rw, 3)

    # Operação Booleana de Corte: Retângulo (1) MINUS Discos (2 e 3)
    gmsh.model.occ.cut([(2, 1)], [(2, 2), (2, 3)], 4)
    gmsh.model.occ.synchronize()

    # 2. Mapeamento das Entidades Geométricas
    surfaces = gmsh.model.getEntities(2)
    curves = gmsh.model.getEntities(1)
    
    injector_tags = []
    producer_tags = []
    wall_tags = []

    # Identifica a qual fronteira cada curva pertence pela posição do seu centro de massa
    for dim, tag in curves:
        x, y, _ = gmsh.model.occ.getCenterOfMass(dim, tag)
        
        dist_inj = math.hypot(x, y)
        dist_prod = math.hypot(x - L, y - L)
        
        # Margem de tolerância (1.1) para garantir a correta identificação dos arcos
        if dist_inj < rw * 1.1:
            injector_tags.append(tag)
        elif dist_prod < rw * 1.1:
            producer_tags.append(tag)
        else:
            wall_tags.append(tag)

    # 3. Definição dos Physical Groups (essenciais para as marcações de fronteira no Firedrake)
    # IDs das fronteiras: 1=Injetor, 2=Produtor, 3=Paredes fechadas
    gmsh.model.addPhysicalGroup(1, injector_tags, 1)
    gmsh.model.setPhysicalName(1, 1, "Injector")

    gmsh.model.addPhysicalGroup(1, producer_tags, 2)
    gmsh.model.setPhysicalName(1, 2, "Producer")

    gmsh.model.addPhysicalGroup(1, wall_tags, 3)
    gmsh.model.setPhysicalName(1, 3, "Walls")

    # Domínio interno
    gmsh.model.addPhysicalGroup(2, [s[1] for s in surfaces], 1)
    gmsh.model.setPhysicalName(2, 1, "Domain")

    # 4. Refinamento de Malha (Controle do Tamanho de Elemento)
    points = gmsh.model.getEntities(0)
    for dim, tag in points:
        x, y, _ = gmsh.model.occ.getCenterOfMass(dim, tag)
        dist_inj = math.hypot(x, y)
        dist_prod = math.hypot(x - L, y - L)
        
        # Aplica uma malha mais fina (lc_well) nas bordas do poço e mais grossa no centro
        if dist_inj < rw * 1.5 or dist_prod < rw * 1.5:
            gmsh.model.mesh.setSize([(dim, tag)], lc_well)
        else:
            gmsh.model.mesh.setSize([(dim, tag)], lc_domain)

    # 5. Geração e Exportação
    gmsh.model.mesh.generate(2)
    gmsh.write(output_msh)
    gmsh.finalize()
    
    return output_msh

if __name__ == "__main__":
    # Teste rápido se o script for rodado sozinho
    generate_fivespot_mesh()
    print("Malha gerada com sucesso.")